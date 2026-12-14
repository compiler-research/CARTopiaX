/*
 * Copyright 2025 compiler-research.org, Salvador de la Torre Gonzalez, Luciana
 * Melina Luque
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 *     http://www.apache.org/licenses/LICENSE-2.0
 *     SPDX-License-Identifier: Apache-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 *
 * This file contains a model developed under Google Summer of Code (GSoC)
 * for the compiler-research.org organization.
 */

#include "forces/forces_tumor_cart.h"
#include "agents/tumor_cell.h"
#include "params/hyperparams.h"
#include "utils/utils_aux.h"
#include "core/agent/agent.h"
#include "core/agent/cell.h"
#include "core/container/math_array.h"
#include "core/interaction_force.h"
#include "core/param/param.h"
#include "core/real_t.h"
#include <algorithm>
#include <cmath>
#include <memory>
#include <typeinfo>

namespace bdm {

Real4 InteractionVelocity::Calculate(const Agent* lhs, const Agent* rhs) const {
  // Every agent in this model is a Cell (TumorCell or CarTCell)
  // below already relied on that by dereferencing without a null check.
  // NOLINTBEGIN(cppcoreguidelines-pro-type-static-cast-downcast)
  const auto* a = static_cast<const Cell*>(lhs);
  const auto* b = static_cast<const Cell*>(rhs);
  // NOLINTEND(cppcoreguidelines-pro-type-static-cast-downcast)

  // Ignore self-interaction
  if (a->GetUid() == b->GetUid()) {
    return {0.0, 0.0, 0.0, 0.0};
  }

  const auto* sparams = Simulation::GetActive()->GetParam()->Get<SimParam>();

  Real3 displacement = a->GetPosition() - b->GetPosition();

  // For periodic boundary conditions, we need to adjust the displacement
  displacement[0] =
      displacement[0] -
      (sparams->bounded_space_length) *
          round(displacement[0] / (sparams->bounded_space_length));
  displacement[1] =
      displacement[1] -
      (sparams->bounded_space_length) *
          round(displacement[1] / (sparams->bounded_space_length));
  displacement[2] =
      displacement[2] -
      (sparams->bounded_space_length) *
          round(displacement[2] / (sparams->bounded_space_length));

  const real_t dist_sq = displacement[0] * displacement[0] +
                         displacement[1] * displacement[1] +
                         displacement[2] * displacement[2];
  const real_t distance = std::max(std::sqrt(dist_sq), kEpsilonDistance);

  const real_t radius_a = a->GetDiameter() / kHalf;
  const real_t radius_b = b->GetDiameter() / kHalf;
  const real_t combined_radius = radius_a + radius_b;
  real_t temp_r = 0.0;

  // TumorCell has no subclasses, so an exact type check gives the same answer
  // as dynamic_cast without walking the class hierarchy for every pair.
  // NOLINTBEGIN(cppcoreguidelines-pro-type-static-cast-downcast)
  const auto* a_tumor = (typeid(*a) == typeid(TumorCell))
                            ? static_cast<const TumorCell*>(a)
                            : nullptr;
  const auto* b_tumor = (typeid(*b) == typeid(TumorCell))
                            ? static_cast<const TumorCell*>(b)
                            : nullptr;
  // NOLINTEND(cppcoreguidelines-pro-type-static-cast-downcast)

  if (distance < combined_radius) {
    // 1 - d/combined_radius
    temp_r = 1.0 - distance / combined_radius;
    // (1 - d/combined_radius)^2
    temp_r *= temp_r;

    real_t repulsion = NAN;

    if ((a_tumor != nullptr) && (b_tumor != nullptr)) {
      // two tumor cells
      // std::sqrt(sparams->cell_repulsion_between_tumor_tumor *
      // sparams->cell_repulsion_between_tumor_tumor);
      repulsion = sparams->cell_repulsion_between_tumor_tumor;
    } else if ((a_tumor == nullptr) && (b_tumor == nullptr)) {
      // two CAR-T cells
      // std::sqrt(sparams->cell_repulsion_between_cart_cart*sparams->cell_repulsion_between_cart_cart);
      repulsion = sparams->cell_repulsion_between_cart_cart;
    } else {
      // one tumor cell and one CAR-T
      repulsion = std::sqrt(sparams->cell_repulsion_between_cart_tumor *
                            sparams->cell_repulsion_between_tumor_cart);
    }

    temp_r *= repulsion;
  }

  // Adhesion
  const real_t max_interaction_distance =
      sparams->max_relative_adhesion_distance * combined_radius;

  if (distance < max_interaction_distance) {
    // 1 - d/S
    real_t temp_a = 1.0 - distance / max_interaction_distance;
    // (1-d/S)^2
    temp_a *= temp_a;
    // Initialize to NAN
    real_t adhesion = NAN;
    if ((a_tumor != nullptr) && (b_tumor != nullptr)) {
      // two tumor cells
      adhesion = sparams->cell_adhesion_between_tumor_tumor;
    } else if ((a_tumor == nullptr) && (b_tumor == nullptr)) {
      // two CAR-T cells
      adhesion = sparams->cell_adhesion_between_cart_cart;
    } else {
      // one tumor cell and one CAR-T
      adhesion = std::sqrt(sparams->cell_adhesion_between_cart_tumor *
                           sparams->cell_adhesion_between_tumor_cart);
    }

    temp_a *= adhesion;
    temp_r -= temp_a;
  }

  if (std::abs(temp_r) < kEpsilon) {
    return {0.0, 0.0, 0.0, 0.0};
  }
  const real_t force_magnitude = temp_r / distance;

  return {force_magnitude * displacement[0], force_magnitude * displacement[1],
          force_magnitude * displacement[2],
          // 4th component is unused
          0.0};
}

InteractionForce* InteractionVelocity::NewCopy() const {
  return std::make_unique<InteractionVelocity>().release();
}

}  // namespace bdm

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

#include "diffusion/diffusion_thomas_algorithm.h"
#include "interfaces/substance_interactor.h"
#include "params/hyperparams.h"
#include "core/agent/agent.h"
#include "core/container/math_array.h"
#include "core/diffusion/continuum_interface.h"
#include "core/diffusion/diffusion_grid.h"
#include "core/param/param.h"
#include "core/real_t.h"
#include "core/resource_manager.h"
#include "core/scheduler.h"
#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <omp.h>
#include <string>
#include <utility>
#include <vector>

namespace bdm {

DiffusionThomasAlgorithm::DiffusionThomasAlgorithm(
    int substance_id, std::string substance_name, real_t dc, real_t mu,
    int resolution, real_t dt, bool dirichlet_border, bool diffuse_on_z_axis)
    : DiffusionGrid(substance_id, std::move(substance_name), dc, mu,
                    resolution),
      resolution_(static_cast<int>(GetResolution())),
      d_space_(static_cast<real_t>(Simulation::GetActive()
                                       ->GetParam()
                                       ->Get<SimParam>()
                                       ->bounded_space_length) /
               static_cast<real_t>(resolution_)),
      dirichlet_border_(dirichlet_border),
      diffuse_on_z_axis_(diffuse_on_z_axis),
      jump_i_(1),
      jump_j_(resolution_),
      jump_(resolution_ * resolution_),
      spatial_diffusion_coeff_(dc * dt / (d_space_ * d_space_)),
      neg_diffusion_factor_(-spatial_diffusion_coeff_),
      // NOLINTNEXTLINE(cppcoreguidelines-avoid-magic-numbers,readability-magic-numbers)
      temporal_decay_coeff_(mu * dt / (diffuse_on_z_axis ? 3.0 : 2.0)),
      central_coeff_(1.0 + 2 * spatial_diffusion_coeff_ +
                     temporal_decay_coeff_),
      edge_coeff_(1.0 + spatial_diffusion_coeff_ + temporal_decay_coeff_),
      thomas_c_x_(resolution_, neg_diffusion_factor_),
      thomas_denom_x_(resolution_, central_coeff_),
      thomas_c_y_(resolution_, neg_diffusion_factor_),
      thomas_denom_y_(resolution_, central_coeff_),
      thomas_c_z_(resolution_, neg_diffusion_factor_),
      thomas_denom_z_(resolution_, central_coeff_) {
  SetTimeStep(dt);
  // Initialize the denominators and coefficients for the Thomas algorithm
  InitializeThomasAlgorithmVectors(thomas_denom_x_, thomas_c_x_);
  InitializeThomasAlgorithmVectors(thomas_denom_y_, thomas_c_y_);
  InitializeThomasAlgorithmVectors(thomas_denom_z_, thomas_c_z_);
}

void DiffusionThomasAlgorithm::InitializeThomasAlgorithmVectors(
    std::vector<real_t>& thomas_denom, std::vector<real_t>& thomas_c) const {
  thomas_denom[0] = edge_coeff_;
  thomas_denom[resolution_ - 1] = edge_coeff_;
  if (resolution_ == 1) {
    thomas_denom[0] = 1.0 + temporal_decay_coeff_;
  }
  thomas_c[0] /= thomas_denom[0];
  for (int i = 1; i < resolution_; ++i) {
    thomas_denom[i] += spatial_diffusion_coeff_ * thomas_c[i - 1];
    thomas_c[i] /= thomas_denom[i];
  }
}

// Apply Dirichlet boundary conditions to the grid
void DiffusionThomasAlgorithm::ApplyDirichletBoundaryConditions() {
  // FIXME: Fix BioDynaMo by returning a view or c++20 std::span.
  const int n = resolution_;
  const size_t nn = static_cast<size_t>(n) * n;
  const size_t face = 2 * nn;
  assert(boundary_values_.size() == 3 * face &&
         "DiffuseChemical must update the boundary values before this runs");
  const real_t* const v = boundary_values_.data();
  const int last = n - 1;
  auto faces = [last](int i) {
    return static_cast<int>(i == 0) + static_cast<int>(i == last);
  };
  auto write = [&](int x, int y, int z, real_t value) {
    const size_t idx =
        static_cast<size_t>(z) * nn + static_cast<size_t>(y) * n + x;
    const int k = faces(x) + faces(y) + faces(z);
    for (int r = 0; r < k; r++) {
      SetConcentration(idx, value);
    }
  };

  // NOLINTBEGIN(cppcoreguidelines-pro-bounds-pointer-arithmetic)
  // z = 0 and z = n - 1: whole faces
  // Flattens each 2D face across DiffuseChemical()'s thread team; because the
  // Z, Y, and X loops write to disjoint voxel sets, nowait skips two redundant
  // inter-face barriers and the trailing omp barrier syncs once before ADI.
#pragma omp for collapse(2) nowait
  for (int y = 0; y < n; y++) {
    for (int x = 0; x < n; x++) {
      const size_t i = 2 * (static_cast<size_t>(y) * n + x);
      write(x, y, 0, v[i]);
      if (last != 0) {
        write(x, y, last, v[i + 1]);
      }
    }
  }
  // y = 0 and y = n - 1, without the z faces
#pragma omp for collapse(2) nowait
  for (int z = 1; z < last; z++) {
    for (int x = 0; x < n; x++) {
      const size_t i = face + 2 * (static_cast<size_t>(z) * n + x);
      write(x, 0, z, v[i]);
      write(x, last, z, v[i + 1]);
    }
  }
  // x = 0 and x = n - 1, without the z and y faces
#pragma omp for collapse(2) nowait
  for (int z = 1; z < last; z++) {
    for (int y = 1; y < last; y++) {
      const size_t i = 2 * face + 2 * (static_cast<size_t>(z) * n + y);
      write(0, y, z, v[i]);
      write(last, y, z, v[i + 1]);
    }
  }
  // NOLINTEND(cppcoreguidelines-pro-bounds-pointer-arithmetic)
#pragma omp barrier
}

// Computing the boundary values in the order ApplyDirichletBoundaryConditions
// writes them, using the same coordinate expressions as before.
void DiffusionThomasAlgorithm::ComputeBoundaryValues(real_t origin,
                                                     real_t simulated_time) {
  const int n = resolution_;
  const size_t face = 2 * static_cast<size_t>(n) * n;
  boundary_values_.resize(3 * face);
  real_t* const v = boundary_values_.data();
  const BoundaryCondition* bc = GetBoundaryCondition();

  // NOLINTBEGIN(cppcoreguidelines-pro-bounds-pointer-arithmetic,openmp-use-default-none)
  // Caches boundary value outside the ADI parallel region when inputs change
  // each collapse(2) loop writes a disjoint slice of boundary_values_ , so
  // nowait skips inter-face barriers until the parallel region's exit barrier.
#pragma omp parallel
  {
    // z = 0 and z = n - 1
#pragma omp for collapse(2) nowait
    for (int y = 0; y < n; y++) {
      for (int x = 0; x < n; x++) {
        const real_t real_x = origin + x * d_space_;
        const real_t real_y = origin + y * d_space_;
        const size_t i = 2 * (static_cast<size_t>(y) * n + x);
        int z = 0;
        v[i] =
            bc->Evaluate(real_x, real_y, origin + z * d_space_, simulated_time);
        z = n - 1;
        v[i + 1] =
            bc->Evaluate(real_x, real_y, origin + z * d_space_, simulated_time);
      }
    }
    // y = 0 and y = n - 1
#pragma omp for collapse(2) nowait
    for (int z = 0; z < n; z++) {
      for (int x = 0; x < n; x++) {
        const real_t real_x = origin + x * d_space_;
        const real_t real_z = origin + z * d_space_;
        const size_t i = face + 2 * (static_cast<size_t>(z) * n + x);
        int y = 0;
        v[i] =
            bc->Evaluate(real_x, origin + y * d_space_, real_z, simulated_time);
        y = n - 1;
        v[i + 1] =
            bc->Evaluate(real_x, origin + y * d_space_, real_z, simulated_time);
      }
    }
    // x = 0 and x = n - 1
#pragma omp for collapse(2) nowait
    for (int z = 0; z < n; z++) {
      for (int y = 0; y < n; y++) {
        const real_t real_y = origin + y * d_space_;
        const real_t real_z = origin + z * d_space_;
        const size_t i = 2 * face + 2 * (static_cast<size_t>(z) * n + y);
        int x = 0;
        v[i] =
            bc->Evaluate(origin + x * d_space_, real_y, real_z, simulated_time);
        x = n - 1;
        v[i + 1] =
            bc->Evaluate(origin + x * d_space_, real_y, real_z, simulated_time);
      }
    }
  }
  // NOLINTEND(cppcoreguidelines-pro-bounds-pointer-arithmetic,openmp-use-default-none)
}

// Flattens the 3D coordinates (x, y, z) into a 1D index
size_t DiffusionThomasAlgorithm::GetBoxIndex(size_t x, size_t y,
                                             size_t z) const {
  assert(static_cast<int>(x) < resolution_ &&
         static_cast<int>(y) < resolution_ &&
         static_cast<int>(z) < resolution_ &&
         "GetBoxIndex: coordinate out of bounds");
  return z * resolution_ * resolution_ + y * resolution_ + x;
}

void DiffusionThomasAlgorithm::Step(real_t /*dt*/) {
  // check if diffusion coefficient and decay constant are 0
  // i.e. if we don't need to calculate diffusion update
  if (IsFixedSubstance()) {
    return;
  }
  DiffuseChemical();

  // This should be done considering different border cases instead of using the
  // dirichlet_border_ flag. However, there is a bug in BioDynaMo that makes
  // bc_type be "Neumann" no matter what. In future versions of BioDynaMo this
  // should be fixed
}
// This method solves the Diffusion Diferential equation using the Alternating
// Direction Implicit approach
void DiffusionThomasAlgorithm::DiffuseChemical() {
  if (dirichlet_border_) {
    const int32_t* dimensions_ptr = GetDimensionsPtr();
    // NOLINTNEXTLINE(cppcoreguidelines-pro-bounds-pointer-arithmetic)
    const real_t origin = dimensions_ptr[0];
    const real_t simulated_time = GetSimulatedTime();
    const size_t face = 2 * static_cast<size_t>(resolution_) * resolution_;
    if (boundary_values_.size() != 3 * face ||
        simulated_time != boundary_values_time_ ||
        origin != boundary_values_origin_ ||
        GetBoundaryCondition() != boundary_values_bc_) {
      ComputeBoundaryValues(origin, simulated_time);
      boundary_values_time_ = simulated_time;
      boundary_values_origin_ = origin;
      boundary_values_bc_ = GetBoundaryCondition();
    }
  }
// Opens a single thread across all boundary updates and X/Y/Z ADI
// sweeps to avoid 6-7 fork/join cycles per diffusion step;
// barriers inside boundary and directional loops preserve sweep ordering.

// NOLINTNEXTLINE(openmp-use-default-none)
#pragma omp parallel
  {
    ApplyBoundaryConditionsIfNeeded();

    // Solve for X-direction (direction = 0)
    SolveDirectionThomas(0);
    ApplyBoundaryConditionsIfNeeded();

    // Solve for Y-direction (direction = 1)
    SolveDirectionThomas(1);
    ApplyBoundaryConditionsIfNeeded();

    // Solve for Z-direction (direction = 2) if diffuse_on_z_axis is true
    if (diffuse_on_z_axis_) {
      SolveDirectionThomas(2);
      ApplyBoundaryConditionsIfNeeded();
    }
  }

  // Change of concentration levels because of agents. Keeps its own parallel
  // region: its list rebuild has serial parts that are simpler outside the one
  // above.
  ComputeConsumptionsSecretions();
}

void DiffusionThomasAlgorithm::ApplyBoundaryConditionsIfNeeded() {
  if (dirichlet_border_) {
    ApplyDirichletBoundaryConditions();
  }
}

void DiffusionThomasAlgorithm::SolveDirectionThomas(int direction) {
  const std::array<const std::vector<real_t>*, 3> all_denoms = {
      &thomas_denom_x_, &thomas_denom_y_, &thomas_denom_z_};

  const std::array<const std::vector<real_t>*, 3> all_c = {
      &thomas_c_x_, &thomas_c_y_, &thomas_c_z_};

  const std::array<int, 3> all_jumps = {jump_i_, jump_j_, jump_};

  const std::vector<real_t>& thomas_denom = *all_denoms.at(direction);
  const std::vector<real_t>& thomas_c = *all_c.at(direction);
  const int jump = all_jumps.at(direction);

// Distributes independent 2D planes across the active thread team.
//(with low scheduling overhead and tail load balancing via (guided). while
// inner loop vectorize across lines in each plane.implicit exit barrier syncs
// axes.
#pragma omp for schedule(guided)
  for (int outer = 0; outer < resolution_; outer++) {
    // ForwardElimination step
    ForwardElimination(direction, outer, thomas_denom, jump);
    // Back substitution step
    BackSubstitution(direction, outer, thomas_c, jump);
  }
}
void DiffusionThomasAlgorithm::ForwardElimination(
    int direction, int outer, const std::vector<real_t>& thomas_denom,
    int jump) {
  // NOLINTBEGIN(cppcoreguidelines-pro-bounds-pointer-arithmetic)
  real_t* const c = c1_.data();
  const real_t* const denom = thomas_denom.data();
  const real_t coeff = spatial_diffusion_coeff_;
  const int n = resolution_;

  const size_t base = GetLoopIndex(direction, outer, 0, 0);
  const size_t inner_step = jump;
  const size_t middle_step = (direction == 0) ? jump_j_ : jump_i_;

  for (int middle = 0; middle < n; middle++) {
    const size_t ind = base + middle * middle_step;
    SetConcentration(ind, c[ind] / denom[0]);
  }
  // Forward elimination loop
  for (int inner = 1; inner < n; inner++) {
    const real_t d = denom[inner];
    const size_t row = base + inner * inner_step;
    for (int middle = 0; middle < n; middle++) {
      const size_t ind = row + middle * middle_step;
      SetConcentration(ind, (c[ind] + coeff * c[ind - inner_step]) / d);
    }
  }
  // NOLINTEND(cppcoreguidelines-pro-bounds-pointer-arithmetic)
}

void DiffusionThomasAlgorithm::BackSubstitution(
    int direction, int outer, const std::vector<real_t>& thomas_c, int jump) {
  // NOLINTBEGIN(cppcoreguidelines-pro-bounds-pointer-arithmetic)
  real_t* const c = c1_.data();
  const real_t* const coeffs = thomas_c.data();
  const int n = resolution_;

  const size_t base = GetLoopIndex(direction, outer, 0, 0);
  const size_t inner_step = jump;
  const size_t middle_step = (direction == 0) ? jump_j_ : jump_i_;

  // Back substitution loop
  for (int inner = n - 2; inner >= 0; inner--) {
    const real_t coeff = coeffs[inner];
    const size_t row = base + inner * inner_step;
    for (int middle = 0; middle < n; middle++) {
      const size_t ind = row + middle * middle_step;
      SetConcentration(ind, c[ind] - coeff * c[ind + inner_step]);
    }
  }
  // NOLINTEND(cppcoreguidelines-pro-bounds-pointer-arithmetic)
}

size_t DiffusionThomasAlgorithm::GetLoopIndex(int direction, int outer,
                                              int middle, int inner) const {
  switch (direction) {
    case 0:  // X-direction: outer=k, middle=j, inner=i
      return GetBoxIndex(inner, middle, outer);
    case 1:  // Y-direction: outer=k, middle=i, inner=j
      return GetBoxIndex(middle, inner, outer);
    case 2:  // Z-direction: outer=j, middle=i, inner=k
      return GetBoxIndex(middle, outer, inner);
    default:
      return 0;
  }
}

void DiffusionThomasAlgorithm::RebuildUptakeList() {
  ResourceManager* rm = bdm::Simulation::GetActive()->GetResourceManager();

  // Collect the agents in ForEachAgent order. Agents that do not interact
  // with substances get an index past the end of the grid and are skipped.
  uptakes_.resize(rm->GetNumAgents());

  const size_t not_interactor = std::numeric_limits<size_t>::max();
  const int numa_nodes = ThreadInfo::GetInstance()->GetNumaNodes();

  size_t offset = 0;

  for (int numa = 0; numa < numa_nodes; numa++) {
    const auto num_agents = static_cast<int64_t>(rm->GetNumAgents(numa));

// Collects agent interactors and voxel indices in parallel into disjoint
// ForEachAgent ordered slots in uptakes_ for stable counting sort.

// NOLINTNEXTLINE(openmp-use-default-none)
#pragma omp parallel for
    for (int64_t i = 0; i < num_agents; i++) {
      Agent* agent =
          rm->GetAgent(AgentHandle(static_cast<AgentHandle::NumaNode_t>(numa),
                                   static_cast<AgentHandle::ElementIdx_t>(i)));

      auto* interactor = dynamic_cast<ISubstanceInteractor*>(agent);

      const size_t idx = (interactor != nullptr)
                             ? DiffusionGrid::GetBoxIndex(agent->GetPosition())
                             : not_interactor;

      uptakes_[offset + i] = {idx, interactor, agent};
    }

    offset += num_agents;
  }

  const auto by_idx = [](const Uptake& a, const Uptake& b) {
    return a.idx < b.idx;
  };

  const size_t num_boxes = GetNumBoxes();
  const size_t n = uptakes_.size();

  // Count how many agents are in each voxel.
  box_pos_.assign(num_boxes, 0);
  for (size_t i = 0; i < n; i++) {
    const size_t idx = uptakes_[i].idx;
    if (idx < num_boxes) {
      box_pos_[idx]++;
    }
  }

  // Turning the counts into start positions, and record where each
  //    non-empty voxel's group starts.
  group_starts_.clear();
  size_t pos = 0;
  for (size_t b = 0; b < num_boxes; b++) {
    const size_t count = box_pos_[b];
    box_pos_[b] = pos;
    if (count != 0) {
      group_starts_.push_back(pos);
    }
    pos += count;
  }
  in_bounds_ = pos;
  group_starts_.push_back(in_bounds_);

  // Putting every agent at its voxel's next free slot, going through the
  // list in original order (this keeps it stable). Agents outside the
  // grid go to the tail.
  sorted_.resize(n);
  size_t tail = in_bounds_;
  for (size_t i = 0; i < n; i++) {
    const Uptake& u = uptakes_[i];
    if (u.idx < num_boxes) {
      sorted_[box_pos_[u.idx]++] = u;
    } else {
      sorted_[tail++] = u;
    }
  }

  std::stable_sort(sorted_.begin() + static_cast<std::ptrdiff_t>(in_bounds_),
                   sorted_.end(), by_idx);

  uptakes_.swap(sorted_);
  const size_t num_groups = group_starts_.size() - 1;
  const size_t num_tasks =
      std::min(num_groups, 8 * static_cast<size_t>(omp_get_max_threads()));

  task_bounds_.assign(1, 0);
  for (size_t k = 1; k <= num_tasks; k++) {
    const size_t target = in_bounds_ * k / num_tasks;
    task_bounds_.push_back(static_cast<size_t>(
        std::lower_bound(group_starts_.begin(), group_starts_.end(), target) -
        group_starts_.begin()));
  }
}

// Returns to another grid that already built its own uptake list this iteration
// and has exactly the same voxel layout, so its list is valid here too.
const DiffusionThomasAlgorithm* DiffusionThomasAlgorithm::FindSharedUptakeList(
    uint64_t iteration) const {
  const DiffusionThomasAlgorithm* found = nullptr;
  bdm::Simulation::GetActive()->GetResourceManager()->ForEachContinuum(
      [&](Continuum* cm) {
        const auto* other = dynamic_cast<const DiffusionThomasAlgorithm*>(cm);
        if (found == nullptr && other != nullptr && other != this &&
            other->uptake_source_ == other &&
            other->uptake_iteration_ == iteration &&
            other->GetNumBoxes() == GetNumBoxes() &&
            other->GetBoxLength() == GetBoxLength() &&
            other->GetDimensions() == GetDimensions()) {
          found = other;
        }
      });
  return found;
}
void DiffusionThomasAlgorithm::ComputeConsumptionsSecretions() {
  // Computes substance consumption and secretion across all interacting cells.
  // Agents are grouped by chemical voxel once per step (shared across grids
  // with identical geometry) so non-empty voxels can be updated  independently
  // in parallel , while out-of-bounds agents fall back to the locked path
  // below.
  const uint64_t iteration =
      bdm::Simulation::GetActive()->GetScheduler()->GetSimulatedSteps();

  if (iteration != uptake_iteration_) {
    uptake_source_ = FindSharedUptakeList(iteration);
    if (uptake_source_ == nullptr) {
      RebuildUptakeList();
      uptake_source_ = this;
    }
    uptake_iteration_ = iteration;
  }
  const DiffusionThomasAlgorithm& src = *uptake_source_;
  const std::vector<Uptake>& uptakes = src.uptakes_;
  const std::vector<size_t>& group_starts = src.group_starts_;
  const std::vector<size_t>& task_bounds = src.task_bounds_;
  const size_t in_bounds = src.in_bounds_;

  real_t* const c = c1_.data();
  const real_t lower = GetLowerThreshold();
  const real_t upper = GetUpperThreshold();
  const int substance_id = GetContinuumId();

  // NOLINTBEGIN(cppcoreguidelines-pro-bounds-pointer-arithmetic,openmp-use-default-none)
  const auto num_tasks = static_cast<int64_t>(task_bounds.size()) - 1;

// Processes disjoint, interaction-balanced voxel groups dynamically without
// per-voxel spinlocks while preserving sequential agent order within each
// voxel and balancing varying per-cell costs.
#pragma omp parallel for schedule(dynamic, 1)
  for (int64_t task = 0; task < num_tasks; task++) {
    for (size_t group = task_bounds[task]; group < task_bounds[task + 1];
         group++) {
      const size_t idx = uptakes[group_starts[group]].idx;
      real_t conc = c[idx];
      for (size_t i = group_starts[group]; i < group_starts[group + 1]; i++) {
        const real_t new_conc =
            uptakes[i].interactor->ConsumeSecreteSubstance(substance_id, conc);
        conc = std::clamp(conc + (new_conc - conc), lower, upper);
      }
      c[idx] = conc;
    }
  }
  // NOLINTEND(cppcoreguidelines-pro-bounds-pointer-arithmetic,openmp-use-default-none)
  for (size_t i = in_bounds; i < uptakes.size(); i++) {
    if (uptakes[i].interactor != nullptr) {
      const Real3& pos = uptakes[i].agent->GetPosition();

      const real_t conc = GetValue(pos);

      const real_t new_conc =
          uptakes[i].interactor->ConsumeSecreteSubstance(substance_id, conc);

      ChangeConcentrationBy(pos, new_conc - conc, InteractionMode::kAdditive,
                            false);
    }
  }
}

}  // namespace bdm

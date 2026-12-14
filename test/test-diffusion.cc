#include "diffusion/diffusion_thomas_algorithm.h"
#include "params/hyperparams.h"
#include <gtest/gtest.h>
#include "biodynamo.h"

#define TEST_NAME typeid(*this).name()

namespace bdm {
class DiffusionThomasAlgorithmTest : public ::testing::Test {
 protected:
  void SetUp() override {
    // Register before constructing the Simulation, as Simulate() does.
    // BioDynaMo materialises the parameter groups while the Simulation is
    // being built, so a group registered afterwards is never visible to
    // Param::Get<SimParam>() -- which then returns null and the first
    // dereference takes the process down.
    auto params = std::make_unique<SimParam>();
    Param::RegisterParamGroup(params.release());
    sim_ = std::make_unique<Simulation>(TEST_NAME);
  }

  void TearDown() override { sim_.reset(); }

  std::unique_ptr<Simulation> sim_;
};

// case: valid index computes correctly
TEST_F(DiffusionThomasAlgorithmTest, GetBoxIndexValidCoordinates) {
  DiffusionThomasAlgorithm grid(0, "test", 1.0, 0.1, 10, 0.01, false, true);
  EXPECT_EQ(grid.GetBoxIndex(4, 3, 2), static_cast<size_t>(234));
  // z * res * res + y * res + x = 2*100 + 3*10 + 4 = 234
}
TEST_F(DiffusionThomasAlgorithmTest, SetConcentrationMatchesLockedPath) {
  auto set_param = [](auto* param) {
    param->bound_space = Param::BoundSpaceMode::kClosed;
    param->min_bound = -100;
    param->max_bound = 100;
  };
  Simulation simulation(TEST_NAME, set_param);
  simulation.GetEnvironment()->Update();
  DiffusionThomasAlgorithm grid(0, "test", 1.0, 0.1, 10, 0.01, false, true);
  grid.Initialize();

  const size_t locked = grid.GetBoxIndex(1, 1, 1);
  const size_t unlocked = grid.GetBoxIndex(2, 2, 2);
  // Mixed magnitudes expose rounding; the last two values hit the thresholds.
  for (const real_t target : {0.1, 1e-12, 3.7, 1e9, 1e-3, -5.0, 2e15}) {
    const real_t current = grid.GetConcentration(locked);
    grid.ChangeConcentrationBy(locked, target - current,
                               InteractionMode::kAdditive, false);
    grid.SetConcentration(unlocked, target);
    EXPECT_EQ(grid.GetConcentration(locked), grid.GetConcentration(unlocked));
  }
}

// case: out of bounds triggers assertion
#ifndef NDEBUG
TEST_F(DiffusionThomasAlgorithmTest, GetBoxIndexOutOfBoundsDeath) {
  DiffusionThomasAlgorithm grid(0, "test", 1000.0, 0.1, 10, 0.01, false);
  EXPECT_DEATH(grid.GetBoxIndex(10, 0, 0), "out of bounds");
}
#endif

}  // namespace bdm

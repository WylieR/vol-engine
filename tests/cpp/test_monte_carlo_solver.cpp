#include "vol_engine/black_scholes.hpp"
#include "vol_engine/market_objects.hpp"
#include "vol_engine/monte_carlo_solver.hpp"
#include "vol_engine/pde_solver.hpp"

#include <cmath>
#include <gtest/gtest.h>
#include <limits>
#include <stdexcept>

TEST(MonteCarloTest, RejectsInvalidInputs) {
  using vol_engine::OptionType;
  namespace bs = vol_engine::black_scholes;

  const double S0 = 100.0;
  const double K = 100.0;
  const double r = 0.05;
  const double sigma = 0.2;
  const double T = 1.0;
  const double q = 0.0;
  const size_t num_paths = 1000;
  const unsigned int seed = 42;

  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();

  EXPECT_THROW(
      bs::monte_carlo_price(OptionType::Call, 0.0, K, r, sigma, T, q, num_paths, seed),
      std::invalid_argument);
  EXPECT_THROW(
      bs::monte_carlo_price(OptionType::Call, -S0, K, r, sigma, T, q, num_paths, seed),
      std::invalid_argument);
  EXPECT_THROW(
      bs::monte_carlo_price(OptionType::Call, S0, 0.0, r, sigma, T, q, num_paths, seed),
      std::invalid_argument);
  EXPECT_THROW(
      bs::monte_carlo_price(OptionType::Call, S0, -K, r, sigma, T, q, num_paths, seed),
      std::invalid_argument);
  EXPECT_THROW(
      bs::monte_carlo_price(OptionType::Call, S0, K, r, -sigma, T, q, num_paths, seed),
      std::invalid_argument);
  EXPECT_THROW(
      bs::monte_carlo_price(OptionType::Call, S0, K, r, sigma, -T, q, num_paths, seed),
      std::invalid_argument);
  EXPECT_THROW(
      bs::monte_carlo_price(OptionType::Call, S0, K, r, sigma, T, q, 0, seed),
      std::invalid_argument);
  EXPECT_THROW(
      bs::monte_carlo_price(OptionType::Call, S0, K, r, sigma, T, q, 1, seed),
      std::invalid_argument);

  EXPECT_THROW(
      bs::monte_carlo_price(OptionType::Call, nan, K, r, sigma, T, q, num_paths, seed),
      std::invalid_argument);
  EXPECT_THROW(
      bs::monte_carlo_price(OptionType::Call, S0, inf, r, sigma, T, q, num_paths, seed),
      std::invalid_argument);
  EXPECT_THROW(
      bs::monte_carlo_price(OptionType::Call, S0, K, nan, sigma, T, q, num_paths, seed),
      std::invalid_argument);
  EXPECT_THROW(
      bs::monte_carlo_price(OptionType::Call, S0, K, r, inf, T, q, num_paths, seed),
      std::invalid_argument);
  EXPECT_THROW(
      bs::monte_carlo_price(OptionType::Call, S0, K, r, sigma, nan, q, num_paths, seed),
      std::invalid_argument);
  EXPECT_THROW(
      bs::monte_carlo_price(OptionType::Call, S0, K, r, sigma, T, inf, num_paths, seed),
      std::invalid_argument);
}

TEST(MonteCarloTest, SameSeedGivesIdenticalResults) {
  using vol_engine::OptionType;
  namespace bs = vol_engine::black_scholes;

  const auto res1 =
      bs::monte_carlo_price(OptionType::Call, 100.0, 100.0, 0.05, 0.2, 1.0, 0.03, 50000, 42);
  const auto res2 =
      bs::monte_carlo_price(OptionType::Call, 100.0, 100.0, 0.05, 0.2, 1.0, 0.03, 50000, 42);
  const auto res_other =
      bs::monte_carlo_price(OptionType::Call, 100.0, 100.0, 0.05, 0.2, 1.0, 0.03, 50000, 99);

  EXPECT_DOUBLE_EQ(res1.price, res2.price);
  EXPECT_DOUBLE_EQ(res1.std_error, res2.std_error);
  EXPECT_NE(res1.price, res_other.price);
}

TEST(MonteCarloTest, AgreesWithAnalyticalAndPDE) {
  using vol_engine::OptionType;
  namespace bs = vol_engine::black_scholes;

  const double S0 = 100.0;
  const double K = 100.0;
  const double r = 0.05;
  const double sigma = 0.2;
  const double T = 1.0;
  const double q = 0.03;
  const size_t num_paths = 200000;
  const size_t numtsteps = 600;
  const size_t numxsteps = 600;
  const unsigned int seed = 42;

  for (const OptionType type : {OptionType::Call, OptionType::Put}) {
    const auto mc = bs::monte_carlo_price(type, S0, K, r, sigma, T, q, num_paths, seed);
    const double analytical = bs::price(type, S0, K, r, sigma, T, q);
    const auto pde_curve =
        bs::solve_pde_crank_nicolson(type, S0, K, r, sigma, T, q, numtsteps, numxsteps);
    const double pde = pde_curve.option_prices[numxsteps / 2];

    EXPECT_GT(mc.std_error, 0.0);
    EXPECT_NEAR(mc.price, analytical, 4.0 * mc.std_error);
    EXPECT_NEAR(mc.price, pde, 4.0 * mc.std_error + 1e-3);
    EXPECT_NEAR(pde, analytical, 1e-3);
  }
}

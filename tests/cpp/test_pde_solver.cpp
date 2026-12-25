#include "vol_engine/black_scholes.hpp"
#include "vol_engine/market_objects.hpp"
#include "vol_engine/pde_solver.hpp"

#include <cmath>
#include <gtest/gtest.h>
#include <stdexcept>
#include <vector>

TEST(CrankNicolsonTest, AgreeswithanalyticalBlackScholes) {
  vol_engine::Market market;
  market.interest_rate = 0.05;
  market.marketid = 1;
  vol_engine::add_asset(market, "TEST", 100.0, 0.2);

  vol_engine::CallOption call_option =
      vol_engine::create_call_option(market, "TEST", 100.0, 1.0);

  const double S0 = market.assets[call_option.assetid].spot;
  const double K = call_option.strike;
  const double r = market.interest_rate;
  const double sigma = market.assets[call_option.assetid].volatility;
  const double T = call_option.expiry;

  size_t numtsteps = 600;
  size_t numxsteps = 600;

  auto result_curve = vol_engine::black_scholes::solve_pde_crank_nicolson(
      vol_engine::OptionType::Call, S0, K, r, sigma, T, 0.0, numtsteps,
      numxsteps);

  double S =
      result_curve.spot_values[numxsteps / 2]; // Midpoint of the spot values
  double analytical_price = vol_engine::black_scholes::price(
      vol_engine::OptionType::Call, S, K, r, sigma, T);
  EXPECT_NEAR(result_curve.option_prices[numxsteps / 2], analytical_price,
              1e-3);
}

TEST(CrankNicolsonTest, RejectsInvalidInputs) {
  vol_engine::Market market;
  market.interest_rate = 0.05;
  market.marketid = 1;
  vol_engine::add_asset(market, "TEST", 100.0, 0.2);

  vol_engine::CallOption call_option =
      vol_engine::create_call_option(market, "TEST", 100.0, 1.0);

  const double S0 = market.assets[call_option.assetid].spot;
  const double K = call_option.strike;
  const double r = market.interest_rate;
  const double sigma = market.assets[call_option.assetid].volatility;
  const double T = call_option.expiry;

  size_t numtsteps = 600;
  size_t numxsteps = 600;

  EXPECT_THROW(vol_engine::black_scholes::solve_pde_crank_nicolson(
                   vol_engine::OptionType::Call, -S0, K, r, sigma, T, 0.0,
                   numtsteps, numxsteps),
               std::invalid_argument);
  EXPECT_THROW(vol_engine::black_scholes::solve_pde_crank_nicolson(
                   vol_engine::OptionType::Call, S0, -K, r, sigma, T, 0.0,
                   numtsteps, numxsteps),
               std::invalid_argument);
  EXPECT_THROW(vol_engine::black_scholes::solve_pde_crank_nicolson(
                   vol_engine::OptionType::Call, S0, K, r, -sigma, T, 0.0,
                   numtsteps, numxsteps),
               std::invalid_argument);
  EXPECT_THROW(vol_engine::black_scholes::solve_pde_crank_nicolson(
                   vol_engine::OptionType::Call, S0, K, r, sigma, -T, 0.0,
                   numtsteps, numxsteps),
               std::invalid_argument);
}

TEST(CrankNicolsonTest, RejectsOutOfBoundsStrike) {
  vol_engine::Market market;
  market.interest_rate = 0.05;
  market.marketid = 1;
  vol_engine::add_asset(market, "TEST", 100.0, 0.2);

  vol_engine::CallOption call_option =
      vol_engine::create_call_option(market, "TEST", 100.0, 1.0);

  const double S0 = market.assets[call_option.assetid].spot;
  const double K = call_option.strike;
  const double r = market.interest_rate;
  const double sigma = market.assets[call_option.assetid].volatility;
  const double T = call_option.expiry;

  size_t numtsteps = 600;
  size_t numxsteps = 600;

  EXPECT_THROW(vol_engine::black_scholes::solve_pde_crank_nicolson(
                   vol_engine::OptionType::Call, S0, K * 10.0, r, sigma, T, 0.0,
                   numtsteps, numxsteps),
               std::invalid_argument);
  EXPECT_THROW(vol_engine::black_scholes::solve_pde_crank_nicolson(
                   vol_engine::OptionType::Call, S0, K * -10.0, r, sigma, T,
                   0.0, numtsteps, numxsteps),
               std::invalid_argument);
}

TEST(CrankNicolsonTest, RejectsInsufficientGridPoints) {
  vol_engine::Market market;
  market.interest_rate = 0.05;
  market.marketid = 1;
  vol_engine::add_asset(market, "TEST", 100.0, 0.2);

  vol_engine::CallOption call_option =
      vol_engine::create_call_option(market, "TEST", 100.0, 1.0);

  const double S0 = market.assets[call_option.assetid].spot;
  const double K = call_option.strike;
  const double r = market.interest_rate;
  const double sigma = market.assets[call_option.assetid].volatility;
  const double T = call_option.expiry;

  EXPECT_THROW(
      vol_engine::black_scholes::solve_pde_crank_nicolson(
          vol_engine::OptionType::Call, S0, K, r, sigma, T, 0.0, 0, 600),
      std::invalid_argument);
  EXPECT_THROW(
      vol_engine::black_scholes::solve_pde_crank_nicolson(
          vol_engine::OptionType::Call, S0, K, r, sigma, T, 0.0, 600, 1),
      std::invalid_argument);
}

TEST(CrankNicolsonTest, ErrorReductionWithIncreasingGridPoints) {
  vol_engine::Market market;
  market.interest_rate = 0.05;
  market.marketid = 1;
  vol_engine::add_asset(market, "TEST", 100.0, 0.2);

  vol_engine::CallOption call_option =
      vol_engine::create_call_option(market, "TEST", 100.0, 1.0);

  const double S0 = market.assets[call_option.assetid].spot;
  const double K = call_option.strike;
  const double r = market.interest_rate;
  const double sigma = market.assets[call_option.assetid].volatility;
  const double T = call_option.expiry;

  size_t numtsteps1 = 100;
  size_t numxsteps1 = 100;
  auto result_curve1 = vol_engine::black_scholes::solve_pde_crank_nicolson(
      vol_engine::OptionType::Call, S0, K, r, sigma, T, 0.0, numtsteps1,
      numxsteps1);
  double price1 = result_curve1.option_prices[numxsteps1 / 2];

  size_t numtsteps2 = 200;
  size_t numxsteps2 = 200;
  auto result_curve2 = vol_engine::black_scholes::solve_pde_crank_nicolson(
      vol_engine::OptionType::Call, S0, K, r, sigma, T, 0.0, numtsteps2,
      numxsteps2);
  double price2 = result_curve2.option_prices[numxsteps2 / 2];

  double analytical_price = vol_engine::black_scholes::price(
      vol_engine::OptionType::Call, S0, K, r, sigma, T);


    double err1 = std::abs(price1 - analytical_price);
    double err2 = std::abs(price2 - analytical_price);
  
    EXPECT_NEAR(err1/err2, 4.0, 0.1) << "Error reduction factor should be approximately 4 when doubling grid points.";

  
}

TEST(CrankNicolsonTest, PutAgreesWithAnalyticalBlackScholes) {
  vol_engine::Market market;
  market.interest_rate = 0.05;
  market.marketid = 1;
  vol_engine::add_asset(market, "TEST", 100.0, 0.2);

  vol_engine::PutOption put_option =
      vol_engine::create_put_option(market, "TEST", 100.0, 1.0);

  const double S0 = market.assets[put_option.assetid].spot;
  const double K = put_option.strike;
  const double r = market.interest_rate;
  const double sigma = market.assets[put_option.assetid].volatility;
  const double T = put_option.expiry;

  size_t numtsteps = 600;
  size_t numxsteps = 600;

  auto result_curve = vol_engine::black_scholes::solve_pde_crank_nicolson(
      vol_engine::OptionType::Put, S0, K, r, sigma, T, 0.0, numtsteps,
      numxsteps);

  double S = result_curve.spot_values[numxsteps / 2];
  double analytical_price = vol_engine::black_scholes::price(
      vol_engine::OptionType::Put, S, K, r, sigma, T);
  EXPECT_NEAR(result_curve.option_prices[numxsteps / 2], analytical_price,
              1e-3);
}

TEST(CrankNicolsonTest, DividendYieldAgreesWithAnalyticalBlackScholes) {
  vol_engine::Market market;
  market.interest_rate = 0.05;
  market.marketid = 1;
  vol_engine::add_asset(market, "TEST", 100.0, 0.2, 0.03);

  vol_engine::CallOption call_option =
      vol_engine::create_call_option(market, "TEST", 100.0, 1.0);

  const double S0 = market.assets[call_option.assetid].spot;
  const double K = call_option.strike;
  const double r = market.interest_rate;
  const double sigma = market.assets[call_option.assetid].volatility;
  const double T = call_option.expiry;
  const double q = market.assets[call_option.assetid].dividend_yield;

  size_t numtsteps = 600;
  size_t numxsteps = 600;

  auto call_curve = vol_engine::black_scholes::solve_pde_crank_nicolson(
      vol_engine::OptionType::Call, S0, K, r, sigma, T, q, numtsteps,
      numxsteps);
  auto put_curve = vol_engine::black_scholes::solve_pde_crank_nicolson(
      vol_engine::OptionType::Put, S0, K, r, sigma, T, q, numtsteps, numxsteps);

  double S = call_curve.spot_values[numxsteps / 2];
  EXPECT_NEAR(call_curve.option_prices[numxsteps / 2],
              vol_engine::black_scholes::price(vol_engine::OptionType::Call, S,
                                               K, r, sigma, T, q),
              1e-3);
  EXPECT_NEAR(put_curve.option_prices[numxsteps / 2],
              vol_engine::black_scholes::price(vol_engine::OptionType::Put, S,
                                               K, r, sigma, T, q),
              1e-3);
}
#include "vol_engine/black_scholes.hpp"
#include "vol_engine/market_objects.hpp"

#include <cmath>
#include <gtest/gtest.h>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

TEST(SummaryStatsTest, ComputesMeanAndUnbiasedVariance) {
  const std::vector<double> data{2.0, 4.0, 4.0, 4.0, 5.0, 5.0, 7.0, 9.0};
  const auto res = vol_engine::compute_summary(data);
  EXPECT_NEAR(res.mean, 5.0, 1e-12);
  EXPECT_NEAR(res.variance, 32.0 / 7.0, 1e-12);
}

TEST(SummaryStatsTest, RejectsTooFewOrNonFiniteInputs) {
  EXPECT_THROW(vol_engine::compute_summary({1.0}), std::invalid_argument);
  const double nan = std::numeric_limits<double>::quiet_NaN();
  EXPECT_THROW(vol_engine::compute_summary({1.0, nan}), std::invalid_argument);
}

TEST(BlackScholesTest, RejectsMismatchedMarketAndOptionIDs) {
  vol_engine::Market market;
  market.interest_rate = 0.05;
  market.marketid = 1;
  vol_engine::add_asset(market, "TEST", 100.0, 0.2);

  vol_engine::CallOption call_option =
      vol_engine::create_call_option(market, "TEST", 100.0, 1.0);

  // Change the market ID to simulate a mismatch
  market.marketid = 2;

  EXPECT_THROW(vol_engine::black_scholes::price(call_option, market, 0.0),
               std::invalid_argument);
}

TEST(BlackScholesTest, CallOptionPricingAtRegularValues) {
  vol_engine::Market market;
  market.interest_rate = 0.05;
  market.marketid = 1;
  vol_engine::add_asset(market, "TEST", 100.0, 0.2);

  vol_engine::CallOption call_option =
      vol_engine::create_call_option(market, "TEST", 100.0, 1.0);

  double price = vol_engine::black_scholes::price(call_option, market, 0.0);

  EXPECT_NEAR(price, 10.450583572185565, 1e-12);
}

TEST(BlackScholesTest, CallOptionPricingAtZeroVolatility) {
  vol_engine::Market market;
  market.interest_rate = 0.05;
  market.marketid = 1;
  vol_engine::add_asset(market, "TEST", 100.0, 0.0);

  vol_engine::CallOption call_option =
      vol_engine::create_call_option(market, "TEST", 100.0, 1.0);

  double price = vol_engine::black_scholes::price(call_option, market, 0.0);

  EXPECT_NEAR(price, std::max(100.0 - 100.0 * exp(-0.05 * 1.0), 0.0), 1e-12);
}

TEST(BlackScholesTest, CallOptionPricingAtZeroTimeToExpiry) {
  vol_engine::Market market;
  market.interest_rate = 0.05;
  market.marketid = 1;
  vol_engine::add_asset(market, "TEST", 100.0, 0.2);

  vol_engine::CallOption call_option =
      vol_engine::create_call_option(market, "TEST", 100.0, 0.0);

  double price = vol_engine::black_scholes::price(call_option, market, 0.0);

  EXPECT_NEAR(price, std::max(100.0 - 100.0, 0.0), 1e-12);
}

TEST(BlackScholesTest, PutOptionPricingAtRegularValues) {
  vol_engine::Market market;
  market.interest_rate = 0.05;
  market.marketid = 1;
  vol_engine::add_asset(market, "TEST", 100.0, 0.2);

  vol_engine::PutOption put_option =
      vol_engine::create_put_option(market, "TEST", 100.0, 1.0);

  double price = vol_engine::black_scholes::price(put_option, market, 0.0);

  EXPECT_NEAR(price, 5.573526022256971, 1e-12);
}

TEST(BlackScholesTest, PutOptionPricingAtZeroVolatility) {
  vol_engine::Market market;
  market.interest_rate = 0.05;
  market.marketid = 1;
  vol_engine::add_asset(market, "TEST", 100.0, 0.0);

  vol_engine::PutOption put_option =
      vol_engine::create_put_option(market, "TEST", 100.0, 1.0);

  double price = vol_engine::black_scholes::price(put_option, market, 0.0);

  EXPECT_NEAR(price, std::max(100.0 * exp(-0.05 * 1.0) - 100.0, 0.0), 1e-12);
}

TEST(BlackScholesTest, PutOptionPricingAtZeroTimeToExpiry) {
  vol_engine::Market market;
  market.interest_rate = 0.05;
  market.marketid = 1;
  vol_engine::add_asset(market, "TEST", 100.0, 0.2);

  vol_engine::PutOption put_option =
      vol_engine::create_put_option(market, "TEST", 100.0, 0.0);

  double price = vol_engine::black_scholes::price(put_option, market, 0.0);

  EXPECT_NEAR(price, std::max(100.0 - 100.0, 0.0), 1e-12);
}

TEST(BlackScholesTest, RejectsInvalidInputs) {
  vol_engine::Market market;
  market.interest_rate = 0.05;
  market.marketid = 1;
  vol_engine::add_asset(market, "TEST", 100.0, 0.2);

  vol_engine::CallOption call_option =
      vol_engine::create_call_option(market, "TEST", 100.0, 1.0);
  vol_engine::PutOption put_option =
      vol_engine::create_put_option(market, "TEST", 100.0, 1.0);

  // not sure if I will allow negative calendar time, for now I will comment it
  // out
  //  EXPECT_THROW(vol_engine::black_scholes::price(call_option, market, -1.0),
  //  std::invalid_argument);

  // Negative time to expiry (calendar_time > expiry)
  EXPECT_THROW(vol_engine::black_scholes::price(call_option, market, 2.0),
               std::invalid_argument);
  EXPECT_THROW(vol_engine::black_scholes::price(put_option, market, 2.0),
               std::invalid_argument);

  // Negative volatility
  market.assets[call_option.assetid].volatility = -0.1;
  EXPECT_THROW(vol_engine::black_scholes::price(call_option, market, 0.0),
               std::invalid_argument);
  market.assets[call_option.assetid].volatility = 0.2;

  // Zero and negative spot price
  market.assets[call_option.assetid].spot = 0.0;
  EXPECT_THROW(vol_engine::black_scholes::price(call_option, market, 0.0),
               std::invalid_argument);
  market.assets[call_option.assetid].spot = -100.0;
  EXPECT_THROW(vol_engine::black_scholes::price(call_option, market, 0.0),
               std::invalid_argument);
  market.assets[call_option.assetid].spot = 100.0;

  // Zero and negative strike price
  call_option.strike = 0.0;
  EXPECT_THROW(vol_engine::black_scholes::price(call_option, market, 0.0),
               std::invalid_argument);
  call_option.strike = -100.0;
  EXPECT_THROW(vol_engine::black_scholes::price(call_option, market, 0.0),
               std::invalid_argument);
  call_option.strike = 100.0;

  // Non-finite inputs
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  market.assets[call_option.assetid].spot = nan;
  EXPECT_THROW(vol_engine::black_scholes::price(call_option, market, 0.0),
               std::invalid_argument);
  market.assets[call_option.assetid].spot = inf;
  EXPECT_THROW(vol_engine::black_scholes::price(call_option, market, 0.0),
               std::invalid_argument);
  market.assets[call_option.assetid].spot = 100.0;

  // Out-of-bounds asset ID
  call_option.assetid = 999;
  EXPECT_THROW(vol_engine::black_scholes::price(call_option, market, 0.0),
               std::invalid_argument);
}

TEST(BlackScholesTest, PutCallParity) {
  vol_engine::Market market;
  market.interest_rate = 0.05;
  market.marketid = 1;
  vol_engine::add_asset(market, "TEST", 100.0, 0.2);

  vol_engine::CallOption call_option =
      vol_engine::create_call_option(market, "TEST", 100.0, 1.0);
  vol_engine::PutOption put_option =
      vol_engine::create_put_option(market, "TEST", 100.0, 1.0);

  double call_price =
      vol_engine::black_scholes::price(call_option, market, 0.0);
  double put_price = vol_engine::black_scholes::price(put_option, market, 0.0);

  double S = market.assets[call_option.assetid].spot;
  double K = call_option.strike;
  double r = market.interest_rate;
  double T = call_option.expiry - 0.0;

  EXPECT_NEAR(call_price - put_price, S - K * std::exp(-r * T), 1e-12);
}

TEST(BlackScholesTest, GreeksComputation) {
  vol_engine::Market market;
  market.interest_rate = 0.05;
  market.marketid = 1;
  vol_engine::add_asset(market, "TEST", 100.0, 0.2);

  vol_engine::CallOption call_option =
      vol_engine::create_call_option(market, "TEST", 100.0, 1.0);

  vol_engine::Greeks greeks =
      vol_engine::black_scholes::greeks(call_option, market, 0.0);

  EXPECT_NEAR(greeks.delta, 0.6368306511756191, 1e-12);
  EXPECT_NEAR(greeks.gamma, 0.0187620173458469, 1e-12);
  EXPECT_NEAR(greeks.vega, 37.5240346916937924, 1e-12);
  EXPECT_NEAR(greeks.theta, -6.4140275464381968, 1e-12);
}

TEST(BlackScholesTest, PutGreeksComputation) {
  vol_engine::Market market;
  market.interest_rate = 0.05;
  market.marketid = 1;
  vol_engine::add_asset(market, "TEST", 100.0, 0.2);

  vol_engine::PutOption put_option =
      vol_engine::create_put_option(market, "TEST", 100.0, 1.0);

  vol_engine::Greeks greeks =
      vol_engine::black_scholes::greeks(put_option, market, 0.0);

  EXPECT_NEAR(greeks.delta, -0.3631693488243809, 1e-12);
  EXPECT_NEAR(greeks.gamma, 0.0187620173458469, 1e-12);
  EXPECT_NEAR(greeks.vega, 37.5240346916937924, 1e-12);
  EXPECT_NEAR(greeks.theta, -1.6578804239346261, 1e-12);
}

TEST(BlackScholesTest, PriceAndGreeksComputation) {
  vol_engine::Market market;
  market.interest_rate = 0.05;
  market.marketid = 1;
  vol_engine::add_asset(market, "TEST", 100.0, 0.2);

  vol_engine::CallOption call_option =
      vol_engine::create_call_option(market, "TEST", 100.0, 1.0);

  vol_engine::PricingResults results =
      vol_engine::black_scholes::price_and_greeks(call_option, market, 0.0);

  EXPECT_NEAR(results.price, 10.450583572185565, 1e-12);
  EXPECT_NEAR(results.greeks.delta, 0.6368306511756191, 1e-12);
  EXPECT_NEAR(results.greeks.gamma, 0.0187620173458469, 1e-12);
  EXPECT_NEAR(results.greeks.vega, 37.5240346916937924, 1e-12);
  EXPECT_NEAR(results.greeks.theta, -6.4140275464381968, 1e-12);
}

TEST(BlackScholesTest, DividendYieldPricingGreeksAndParity) {
  vol_engine::Market market;
  market.interest_rate = 0.05;
  market.marketid = 1;
  vol_engine::add_asset(market, "TEST", 100.0, 0.2, 0.03);

  vol_engine::CallOption call_option =
      vol_engine::create_call_option(market, "TEST", 100.0, 1.0);
  vol_engine::PutOption put_option =
      vol_engine::create_put_option(market, "TEST", 100.0, 1.0);

  vol_engine::PricingResults call_res =
      vol_engine::black_scholes::price_and_greeks(call_option, market, 0.0);
  vol_engine::PricingResults put_res =
      vol_engine::black_scholes::price_and_greeks(put_option, market, 0.0);

  EXPECT_NEAR(call_res.price, 8.652528553942709, 1e-12);
  EXPECT_NEAR(call_res.greeks.delta, 0.5621399977897841, 1e-12);
  EXPECT_NEAR(call_res.greeks.gamma, 0.0189742817897629, 1e-12);
  EXPECT_NEAR(call_res.greeks.vega, 37.9485635795257323, 1e-12);
  EXPECT_NEAR(call_res.greeks.theta, -4.4865099258350059, 1e-12);

  EXPECT_NEAR(put_res.price, 6.730917649163303, 1e-12);
  EXPECT_NEAR(put_res.greeks.delta, -0.4083055357587240, 1e-12);
  EXPECT_NEAR(put_res.greeks.gamma, 0.0189742817897629, 1e-12);
  EXPECT_NEAR(put_res.greeks.vega, 37.9485635795257323, 1e-12);
  EXPECT_NEAR(put_res.greeks.theta, -2.6416994039769595, 1e-12);

  EXPECT_NEAR(call_res.price - put_res.price,
              100.0 * std::exp(-0.03 * 1.0) - 100.0 * std::exp(-0.05 * 1.0),
              1e-12);

  // Check update_asset also sets dividend_yield
  vol_engine::update_asset(market, "TEST", 100.0, 0.2, 0.0);
  EXPECT_NEAR(vol_engine::black_scholes::price(call_option, market, 0.0),
              10.450583572185565, 1e-12);
}

TEST(BlackScholesTest, PriceAndGreeksRejectsMismatchedIDs) {
  vol_engine::Market market;
  market.interest_rate = 0.05;
  market.marketid = 1;
  vol_engine::add_asset(market, "TEST", 100.0, 0.2);

  vol_engine::CallOption call_option =
      vol_engine::create_call_option(market, "TEST", 100.0, 1.0);

  // Change the market ID to simulate a mismatch
  market.marketid = 2;

  EXPECT_THROW(
      vol_engine::black_scholes::price_and_greeks(call_option, market, 0.0),
      std::invalid_argument);
}

TEST(BlackScholesTest, PriceAndGreeksRejectsInvalidInputs) {
  vol_engine::Market market;
  market.interest_rate = 0.05;
  market.marketid = 1;
  vol_engine::add_asset(market, "TEST", 100.0, 0.2);

  vol_engine::CallOption call_option =
      vol_engine::create_call_option(market, "TEST", 100.0, 1.0);

  // Negative time to expiry
  EXPECT_THROW(
      vol_engine::black_scholes::price_and_greeks(call_option, market, 2.0),
      std::invalid_argument);

  // Negative volatility
  market.assets[call_option.assetid].volatility = -0.1;
  EXPECT_THROW(
      vol_engine::black_scholes::price_and_greeks(call_option, market, 0.0),
      std::invalid_argument);
  market.assets[call_option.assetid].volatility = 0.2;

  // Zero and negative spot price
  market.assets[call_option.assetid].spot = 0.0;
  EXPECT_THROW(
      vol_engine::black_scholes::price_and_greeks(call_option, market, 0.0),
      std::invalid_argument);
  market.assets[call_option.assetid].spot = -100.0;
  EXPECT_THROW(
      vol_engine::black_scholes::price_and_greeks(call_option, market, 0.0),
      std::invalid_argument);
  market.assets[call_option.assetid].spot = 100.0;

  // Zero and negative strike price
  call_option.strike = 0.0;
  EXPECT_THROW(
      vol_engine::black_scholes::price_and_greeks(call_option, market, 0.0),
      std::invalid_argument);
  call_option.strike = -100.0;
  EXPECT_THROW(
      vol_engine::black_scholes::price_and_greeks(call_option, market, 0.0),
      std::invalid_argument);
  call_option.strike = 100.0;

  // Non-finite inputs
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  market.assets[call_option.assetid].volatility = nan;
  EXPECT_THROW(
      vol_engine::black_scholes::price_and_greeks(call_option, market, 0.0),
      std::invalid_argument);
  market.interest_rate = inf;
  market.assets[call_option.assetid].volatility = 0.2;
  EXPECT_THROW(
      vol_engine::black_scholes::price_and_greeks(call_option, market, 0.0),
      std::invalid_argument);
  market.interest_rate = 0.05;

  // Out-of-bounds asset ID
  call_option.assetid = 999;
  EXPECT_THROW(
      vol_engine::black_scholes::price_and_greeks(call_option, market, 0.0),
      std::invalid_argument);
}

TEST(BlackScholesTest, GreeksZeroVolatilityAndZeroTimeToExpiry) {
  vol_engine::Market market;
  market.interest_rate = 0.05;
  market.marketid = 1;
  vol_engine::add_asset(market, "TEST", 101.0, 0.0, 0.03);

  vol_engine::CallOption call_option =
      vol_engine::create_call_option(market, "TEST", 100.0, 1.0);
  vol_engine::PutOption put_option =
      vol_engine::create_put_option(market, "TEST", 100.0, 1.0);

  double eq = std::exp(-0.03 * 1.0);
  double S_disc = 101.0 * eq;
  double K_disc = 100.0 * std::exp(-0.05 * 1.0);

  // Zero volatility: ITM call, OTM put
  vol_engine::PricingResults call_zero_vol =
      vol_engine::black_scholes::price_and_greeks(call_option, market, 0.0);
  EXPECT_NEAR(call_zero_vol.price, S_disc - K_disc, 1e-12);
  EXPECT_NEAR(call_zero_vol.greeks.delta, eq, 1e-12);
  EXPECT_NEAR(call_zero_vol.greeks.gamma, 0.0, 1e-12);
  EXPECT_NEAR(call_zero_vol.greeks.vega, 0.0, 1e-12);
  EXPECT_NEAR(call_zero_vol.greeks.theta, 0.03 * S_disc - 0.05 * K_disc, 1e-12);

  vol_engine::PricingResults put_zero_vol =
      vol_engine::black_scholes::price_and_greeks(put_option, market, 0.0);
  EXPECT_NEAR(put_zero_vol.price, 0.0, 1e-12);
  EXPECT_NEAR(put_zero_vol.greeks.delta, 0.0, 1e-12);
  EXPECT_NEAR(put_zero_vol.greeks.gamma, 0.0, 1e-12);
  EXPECT_NEAR(put_zero_vol.greeks.vega, 0.0, 1e-12);
  EXPECT_NEAR(put_zero_vol.greeks.theta, 0.0, 1e-12);

  // Zero volatility: OTM call, ITM put
  vol_engine::update_asset(market, "TEST", 90.0, 0.0, 0.03);
  double S_disc_low = 90.0 * eq;
  vol_engine::PricingResults put_itm_zero_vol =
      vol_engine::black_scholes::price_and_greeks(put_option, market, 0.0);
  EXPECT_NEAR(put_itm_zero_vol.price, K_disc - S_disc_low, 1e-12);
  EXPECT_NEAR(put_itm_zero_vol.greeks.delta, -eq, 1e-12);
  EXPECT_NEAR(put_itm_zero_vol.greeks.gamma, 0.0, 1e-12);
  EXPECT_NEAR(put_itm_zero_vol.greeks.vega, 0.0, 1e-12);
  EXPECT_NEAR(put_itm_zero_vol.greeks.theta, 0.05 * K_disc - 0.03 * S_disc_low,
              1e-12);

  // Zero time to expiry: ITM call, OTM put
  vol_engine::update_asset(market, "TEST", 101.0, 0.2, 0.03);
  call_option.expiry = 0.0;
  put_option.expiry = 0.0;

  vol_engine::Greeks call_zero_time =
      vol_engine::black_scholes::greeks(call_option, market, 0.0);
  EXPECT_NEAR(call_zero_time.delta, 1.0, 1e-12);
  EXPECT_NEAR(call_zero_time.gamma, 0.0, 1e-12);
  EXPECT_NEAR(call_zero_time.vega, 0.0, 1e-12);
  EXPECT_NEAR(call_zero_time.theta, 0.03 * 101.0 - 0.05 * 100.0, 1e-12);

  vol_engine::Greeks put_zero_time =
      vol_engine::black_scholes::greeks(put_option, market, 0.0);
  EXPECT_NEAR(put_zero_time.delta, 0.0, 1e-12);
  EXPECT_NEAR(put_zero_time.gamma, 0.0, 1e-12);
  EXPECT_NEAR(put_zero_time.vega, 0.0, 1e-12);
  EXPECT_NEAR(put_zero_time.theta, 0.0, 1e-12);

  // Zero time to expiry: ATM call and put
  vol_engine::update_asset(market, "TEST", 100.0, 0.2, 0.03);
  vol_engine::Greeks call_atm_zero_time =
      vol_engine::black_scholes::greeks(call_option, market, 0.0);
  EXPECT_NEAR(call_atm_zero_time.delta, 0.5, 1e-12);
  EXPECT_TRUE(std::isinf(call_atm_zero_time.gamma) &&
              call_atm_zero_time.gamma > 0.0);
  EXPECT_NEAR(call_atm_zero_time.vega, 0.0, 1e-12);
  EXPECT_TRUE(std::isinf(call_atm_zero_time.theta) &&
              call_atm_zero_time.theta < 0.0);
  vol_engine::Greeks put_atm_zero_time =
      vol_engine::black_scholes::greeks(put_option, market, 0.0);
  EXPECT_NEAR(put_atm_zero_time.delta, -0.5, 1e-12);
  EXPECT_TRUE(std::isinf(put_atm_zero_time.gamma) &&
              put_atm_zero_time.gamma > 0.0);
  EXPECT_NEAR(put_atm_zero_time.vega, 0.0, 1e-12);
  EXPECT_TRUE(std::isinf(put_atm_zero_time.theta) &&
              put_atm_zero_time.theta < 0.0);

  // Zero volatility: forward-ATM call and put (S * exp(-qT) == K * exp(-rT))
  call_option.expiry = 1.0;
  put_option.expiry = 1.0;
  double S_fwd_atm = 100.0 * std::exp((0.03 - 0.05) * 1.0);
  vol_engine::update_asset(market, "TEST", S_fwd_atm, 0.0, 0.03);
  double S_disc_atm = S_fwd_atm * eq;
  double expected_vega_atm =
      S_disc_atm * std::sqrt(1.0 / (2.0 * std::numbers::pi));
  vol_engine::PricingResults call_atm_zero_vol =
      vol_engine::black_scholes::price_and_greeks(call_option, market, 0.0);
  EXPECT_NEAR(call_atm_zero_vol.price, 0.0, 1e-12);
  EXPECT_NEAR(call_atm_zero_vol.greeks.delta, 0.5 * eq, 1e-12);
  EXPECT_TRUE(std::isinf(call_atm_zero_vol.greeks.gamma) &&
              call_atm_zero_vol.greeks.gamma > 0.0);
  EXPECT_NEAR(call_atm_zero_vol.greeks.vega, expected_vega_atm, 1e-12);
  EXPECT_NEAR(call_atm_zero_vol.greeks.theta, 0.5 * (0.03 - 0.05) * K_disc,
              1e-12);
  vol_engine::PricingResults put_atm_zero_vol =
      vol_engine::black_scholes::price_and_greeks(put_option, market, 0.0);
  EXPECT_NEAR(put_atm_zero_vol.price, 0.0, 1e-12);
  EXPECT_NEAR(put_atm_zero_vol.greeks.delta, -0.5 * eq, 1e-12);
  EXPECT_TRUE(std::isinf(put_atm_zero_vol.greeks.gamma) &&
              put_atm_zero_vol.greeks.gamma > 0.0);
  EXPECT_NEAR(put_atm_zero_vol.greeks.vega, expected_vega_atm, 1e-12);
  EXPECT_NEAR(put_atm_zero_vol.greeks.theta, 0.5 * (0.05 - 0.03) * K_disc,
              1e-12);
  call_option.expiry = 0.0;
  put_option.expiry = 0.0;

  // Zero time to expiry: ITM put
  vol_engine::update_asset(market, "TEST", 90.0, 0.2, 0.03);
  vol_engine::Greeks put_itm_zero_time =
      vol_engine::black_scholes::greeks(put_option, market, 0.0);
  EXPECT_NEAR(put_itm_zero_time.delta, -1.0, 1e-12);
  EXPECT_NEAR(put_itm_zero_time.theta, 0.05 * 100.0 - 0.03 * 90.0, 1e-12);
}

TEST(BlackScholesTest, ScalarAPIMatchesMarketAPI) {
  using vol_engine::OptionType;
  namespace bs = vol_engine::black_scholes;

  // Regular values with non-zero dividend yield
  EXPECT_NEAR(bs::price(OptionType::Call, 100.0, 100.0, 0.05, 0.2, 1.0, 0.03),
              8.652528553942709, 1e-12);
  EXPECT_NEAR(bs::price(OptionType::Put, 100.0, 100.0, 0.05, 0.2, 1.0, 0.03),
              6.730917649163303, 1e-12);
  EXPECT_NEAR(bs::delta(OptionType::Call, 100.0, 100.0, 0.05, 0.2, 1.0, 0.03),
              0.5621399977897841, 1e-12);
  EXPECT_NEAR(bs::delta(OptionType::Put, 100.0, 100.0, 0.05, 0.2, 1.0, 0.03),
              -0.4083055357587240, 1e-12);
  EXPECT_NEAR(bs::gamma(100.0, 100.0, 0.05, 0.2, 1.0, 0.03), 0.0189742817897629,
              1e-12);
  EXPECT_NEAR(bs::vega(100.0, 100.0, 0.05, 0.2, 1.0, 0.03), 37.9485635795257323,
              1e-12);
  EXPECT_NEAR(bs::theta(OptionType::Call, 100.0, 100.0, 0.05, 0.2, 1.0, 0.03),
              -4.4865099258350059, 1e-12);
  EXPECT_NEAR(bs::theta(OptionType::Put, 100.0, 100.0, 0.05, 0.2, 1.0, 0.03),
              -2.6416994039769595, 1e-12);

  // Default q = 0.0 overload
  EXPECT_NEAR(bs::price(OptionType::Call, 100.0, 100.0, 0.05, 0.2, 1.0),
              10.450583572185565, 1e-12);
  EXPECT_NEAR(bs::vega(100.0, 100.0, 0.05, 0.2, 1.0), 37.5240346916937924,
              1e-12);

  // Degenerate ATM scalar checks
  EXPECT_TRUE(std::isinf(bs::gamma(100.0, 100.0, 0.05, 0.2, 0.0)) &&
              bs::gamma(100.0, 100.0, 0.05, 0.2, 0.0) > 0.0);
  EXPECT_TRUE(
      std::isinf(bs::theta(OptionType::Call, 100.0, 100.0, 0.05, 0.2, 0.0)) &&
      bs::theta(OptionType::Call, 100.0, 100.0, 0.05, 0.2, 0.0) < 0.0);
  EXPECT_NEAR(bs::vega(100.0, 100.0, 0.05, 0.0, 1.0, 0.05),
              100.0 * std::exp(-0.05) *
                  std::sqrt(1.0 / (2.0 * std::numbers::pi)),
              1e-12);
  EXPECT_THROW(bs::delta(OptionType::Call, 0.0, 100.0, 0.05, 0.2, 1.0),
               std::invalid_argument);
}

TEST(BlackScholesTest, SatisfiesBlackScholesPDE) {
  using vol_engine::OptionType;
  namespace bs = vol_engine::black_scholes;

  struct Params {
    double S;
    double K;
    double r;
    double sigma;
    double T;
    double q;
  };

  const std::vector<Params> cases{
      {100.0, 100.0, 0.05, 0.2, 1.0, 0.0},   // ATM, q = 0
      {100.0, 100.0, 0.05, 0.2, 1.0, 0.03},  // ATM, dividend yield
      {120.0, 100.0, 0.04, 0.25, 0.5, 0.02}, // ITM call / OTM put
      {80.0, 100.0, 0.06, 0.3, 2.0, 0.01},   // OTM call / ITM put
      {50.0, 55.0, 0.02, 0.6, 0.05, 0.0},    // Short maturity, high vol
      {250.0, 200.0, 0.0, 0.15, 3.0, 0.04},  // Zero rate, long maturity
      {100.0, 95.0, -0.01, 0.18, 0.75, 0.02} // Negative interest rate
  };

  for (const auto &p : cases) {
    for (const OptionType type : {OptionType::Call, OptionType::Put}) {
      const double V = bs::price(type, p.S, p.K, p.r, p.sigma, p.T, p.q);
      const double d = bs::delta(type, p.S, p.K, p.r, p.sigma, p.T, p.q);
      const double g = bs::gamma(p.S, p.K, p.r, p.sigma, p.T, p.q);
      const double th = bs::theta(type, p.S, p.K, p.r, p.sigma, p.T, p.q);

      // Standard BS PDE: theta + (r - q) S delta + 0.5 sigma^2 S^2 gamma - r V = 0
      const double pde =
          th + (p.r - p.q) * p.S * d +
          0.5 * p.sigma * p.sigma * p.S * p.S * g - p.r * V;
      EXPECT_NEAR(pde, 0.0, 1e-10);
    }
  }
}

TEST(BlackScholesTest, DegenerateThetaSmallTAndSigmaAndTightATM) {
  using vol_engine::OptionType;
  namespace bs = vol_engine::black_scholes;

  const double inv_2sqrt2pi = 1.0 / (2.0 * std::sqrt(2.0 * std::numbers::pi));

  // T = 0, sigma = 0 -> NaN at ATM
  EXPECT_TRUE(
      std::isnan(bs::theta(OptionType::Call, 100.0, 100.0, 0.05, 0.0, 0.0, 0.05)));
  EXPECT_TRUE(
      std::isnan(bs::theta(OptionType::Put, 100.0, 100.0, 0.05, 0.0, 0.0, 0.05)));

  // Both T and sigma tiny & positive: theta uses exact sigma / sqrt(T) ratio
  const double th_1 =
      bs::theta(OptionType::Call, 100.0, 100.0, 0.05, 1e-10, 1e-13, 0.05);
  EXPECT_TRUE(std::isfinite(th_1));
  EXPECT_NEAR(th_1, -100.0 * std::exp(-0.05 * 1e-13) * (1e-10 / std::sqrt(1e-13)) * inv_2sqrt2pi, 1e-12);

  const double th_2 =
      bs::theta(OptionType::Call, 100.0, 100.0, 0.05, 1e-13, 1e-20, 0.05);
  EXPECT_TRUE(std::isfinite(th_2));
  EXPECT_NEAR(th_2, -100.0 * std::exp(-0.05 * 1e-20) * (1e-13 / std::sqrt(1e-20)) * inv_2sqrt2pi, 1e-12);

  const double th_3 =
      bs::theta(OptionType::Call, 100.0, 100.0, 0.05, 1e-5, 1e-20, 0.05);
  EXPECT_TRUE(std::isfinite(th_3));
  EXPECT_NEAR(th_3, -100.0 * std::exp(-0.05 * 1e-20) * (1e-5 / std::sqrt(1e-20)) * inv_2sqrt2pi, 1e-6);

  // Relative diff of 1e-13 with total vol 1e-16 is deep ITM, NOT ATM
  const double S_itm = 100.0 * (1.0 + 1e-13);
  EXPECT_NEAR(bs::delta(OptionType::Call, S_itm, 100.0, 0.05, 1e-10, 1e-12, 0.05),
              std::exp(-0.05 * 1e-12), 1e-12);
  EXPECT_NEAR(bs::gamma(S_itm, 100.0, 0.05, 1e-10, 1e-12, 0.05), 0.0, 1e-12);
  EXPECT_NEAR(bs::theta(OptionType::Put, S_itm, 100.0, 0.05, 1e-10, 1e-12, 0.05),
              0.0, 1e-12);
}

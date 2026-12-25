#pragma once

#include "market_objects.hpp"
#include <vector>

namespace vol_engine {

struct Greeks {
  double delta;
  double gamma;
  double vega;
  double theta;
};

struct PricingResults {
  double price;
  Greeks greeks;
};

namespace black_scholes {
// Assumes calendar_time and option.expiry are in years, and r, q, sigma are
// annualized. Vega and theta are raw partial derivatives (dV/dsigma and
// dV/dt = -dV/dT, unscaled).
// When sigma * sqrt(T) < 1e-14 and forward-ATM (|S_disc - K_disc| <= 1e-14*K_disc),
// Greeks return exact limits (gamma = +inf; theta = -inf when T == 0 and sigma > 0,
// NaN when T == 0 and sigma == 0, else -S_disc*(sigma/sqrt(T))/(2*sqrt(2*pi)) + carry).
// Scalar API: takes raw inputs directly without requiring Market/Option
// objects.
double price(OptionType type, const double S, const double K, const double r, const double sigma,
             const double T, const double q = 0.0);
double delta(OptionType type, const double S, const double K, const double r, const double sigma,
             const double T, const double q = 0.0);
double gamma(const double S, const double K, const double r, const double sigma, const double T,
             const double q = 0.0);
double vega(const double S, const double K, const double r, const double sigma, const double T,
            const double q = 0.0);
double theta(OptionType type, const double S, const double K, const double r, const double sigma,
             const double T, const double q = 0.0);
Greeks greeks(OptionType type, const double S, const double K, const double r, const double sigma,
              const double T, const double q = 0.0);
PricingResults price_and_greeks(OptionType type, const double S, const double K, const double r,
                                const double sigma, const double T, const double q = 0.0);

// Market-framework overloads
double price(const CallOption &option, const Market &market,
             const double calendar_time);
double price(const PutOption &option, const Market &market,
             const double calendar_time);

Greeks greeks(const CallOption &option, const Market &market,
              const double calendar_time);
Greeks greeks(const PutOption &option, const Market &market,
              const double calendar_time);

PricingResults price_and_greeks(const CallOption &option, const Market &market,
                                const double calendar_time);
PricingResults price_and_greeks(const PutOption &option, const Market &market,
                                const double calendar_time);

} // namespace black_scholes

// placeholder for testing framework, will be removed in the future
struct SummaryStats {
  double mean;
  double variance;
};

SummaryStats compute_summary(const std::vector<double> &values);

} // namespace vol_engine
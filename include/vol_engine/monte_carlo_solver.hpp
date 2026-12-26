#pragma once

#include "market_objects.hpp"
#include <cstddef>

namespace vol_engine {

struct Welfords_Recurrence_Stats {

  double mean = 0;
  double M2 = 0;
  size_t size = 0;
};

void add(Welfords_Recurrence_Stats &current, double newval);
 
double compute_variance(const Welfords_Recurrence_Stats &stats);

double compute_SE(const Welfords_Recurrence_Stats &stats);

namespace black_scholes {

struct monte_carlo_pricing_results {

  double price = -999;
  double std_error = -999;
};

monte_carlo_pricing_results monte_carlo_price(
    const OptionType type, const double S0, const double K, const double r,
    const double sigma, const double T, const double q, const size_t num_paths,
    const unsigned int seed);
} // namespace black_scholes

} // namespace vol_engine
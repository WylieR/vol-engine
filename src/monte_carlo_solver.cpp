#include "vol_engine/monte_carlo_solver.hpp"
#include <cmath>
#include <cstddef>
#include <random>
#include <stdexcept>
#include <algorithm>

namespace vol_engine {

double general_euler_maruyama(const double a, const double b, const double dt,
                              const double xcurrent, const double z) {

  return xcurrent + a * dt + b * std::sqrt(dt) * z;
}


void add(Welfords_Recurrence_Stats &current, double newval) {

  current.size++;

  double delta = newval - current.mean;

  current.mean += delta / current.size;

  current.M2 += delta * (newval - current.mean);
}

double compute_variance(const Welfords_Recurrence_Stats &stats) {

  if (stats.size < 2)
    throw std::invalid_argument("welford stats size is too small");

  return stats.M2 / (stats.size - 1);
}

double compute_SE(const Welfords_Recurrence_Stats &stats) {

  return std::sqrt(compute_variance(stats) / (stats.size));
}

namespace black_scholes {

namespace{ double compute_val_at_zero(const OptionType type, const double K,
                           const double x) {

  double S = std::exp(x);

  return (type == OptionType::Call) ? std::max(S - K, 0.0)
                                    : std::max(K - S, 0.0);
}

}

monte_carlo_pricing_results
monte_carlo_price(const OptionType type, const double S0, const double K,
                  const double r, const double sigma, const double T,
                  const double q, const size_t num_paths, const unsigned int seed) {

  if (!std::isfinite(S0) || !std::isfinite(K) || !std::isfinite(r) ||
      !std::isfinite(sigma) || !std::isfinite(T) || !std::isfinite(q) ||
      S0 <= 0.0 || K <= 0.0 || sigma < 0.0 || T < 0.0 || num_paths < 2) {
    throw std::invalid_argument(
        "Invalid input parameters for Monte Carlo pricing.");
  }

  double a = r - q - 0.5 * sigma * sigma;

  double x0 = std::log(S0);
  double XT;
  

  std::mt19937_64 gen(seed);

  std::normal_distribution<double> dist(0.0, 1.0);

  Welfords_Recurrence_Stats running_stats;

  double discount = std::exp(-r * T);

  for (size_t i = 0; i < num_paths; i++) {

    double z = dist(gen);

    XT = general_euler_maruyama(a, sigma, T, x0, z);

    double Y = discount * compute_val_at_zero(type, K, XT);

    add(running_stats, Y);
  }

  return monte_carlo_pricing_results{running_stats.mean,
                                     compute_SE(running_stats)};
}

} // namespace black_scholes

} // namespace vol_engine

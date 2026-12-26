#include "vol_engine/pde_solver.hpp"
#include "vol_engine/market_objects.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace vol_engine {

std::vector<double> tridiagonal_solver(const std::vector<double> &lower_diag,
                                       const std::vector<double> &main_diag,
                                       const std::vector<double> &upper_diag,
                                       const std::vector<double> &rhs) {

  size_t n = main_diag.size();

  if (n < 2 || lower_diag.size() != n - 1 || upper_diag.size() != n - 1 ||
      rhs.size() != n) {
    throw std::invalid_argument("Invalid input sizes for tridiagonal solver.");
  }
  std::vector<double> solution(n);
  std::vector<double> c_prime(n - 1);
  std::vector<double> d_prime(n);

  for (size_t i = 0; i < n; i++) {

    if (i == 0) {
      c_prime[i] = upper_diag[i] / main_diag[i];
      d_prime[i] = rhs[i] / main_diag[i];
    } else if (i < n - 1) {
      double m = main_diag[i] - lower_diag[i - 1] * c_prime[i - 1];
      c_prime[i] = upper_diag[i] / m;
      d_prime[i] = (rhs[i] - lower_diag[i - 1] * d_prime[i - 1]) / m;
    } else {
      d_prime[i] = (rhs[i] - lower_diag[i - 1] * d_prime[i - 1]) /
                   (main_diag[i] - lower_diag[i - 1] * c_prime[i - 1]);
    }
  }

  solution[n - 1] = d_prime[n - 1];

  for (size_t i = n - 1; i-- > 0;) {

    solution[i] = d_prime[i] - c_prime[i] * solution[i + 1];
  }

  return solution;
}

namespace black_scholes {

namespace {
double compute_gmin(const OptionType type, const double xmin, const double K,
                    const double r, const double sigma, const double tau,
                    const double q) {
  if (K < 0.0 || tau < 0.0 || sigma < 0.0) {
    throw std::invalid_argument("Invalid input parameters for computing gmin.");
  }

  const double S_disc = std::exp(xmin) * std::exp(-q * tau);
  const double K_disc = K * std::exp(-r * tau);

  return (type == OptionType::Call) ? 0.0 : std::max(K_disc - S_disc, 0.0);
}

double compute_gmax(const OptionType type, const double xmax, const double K,
                    const double r, const double sigma, const double tau,
                    const double q) {
  if (K < 0.0 || tau < 0.0 || sigma < 0.0) {
    throw std::invalid_argument("Invalid input parameters for computing gmax.");
  }

  const double S_disc = std::exp(xmax) * std::exp(-q * tau);
  const double K_disc = K * std::exp(-r * tau);

  return (type == OptionType::Call) ? std::max(S_disc - K_disc, 0.0) : 0.0;
}
} // namespace
SpotValueCurve solve_pde_crank_nicolson(const OptionType type, const double S0,
                                        const double K, const double r,
                                        const double sigma, const double T,
                                        const double q, const size_t numtsteps,
                                        const size_t numxsteps) {

  if (!std::isfinite(S0) || !std::isfinite(K) || !std::isfinite(r) ||
      !std::isfinite(sigma) || !std::isfinite(T) || !std::isfinite(q) ||
      S0 <= 0.0 || K <= 0.0 || T <= 0.0 || sigma <= 0.0 || numtsteps < 1 ||
      numxsteps < 2) {
    throw std::invalid_argument("Invalid input parameters for PDE solver.");
  }

  double distancefromS0 = 5.0;

  double xmin = std::log(S0) - distancefromS0 * sigma * std::sqrt(T);
  double xmax = std::log(S0) + distancefromS0 * sigma * std::sqrt(T);

  if (std::log(K) < xmin || std::log(K) > xmax) {
    throw std::invalid_argument(
        "Strike price K is out of bounds of the S_grid.");
  }

  double dx = (xmax - xmin) / numxsteps;
  double dt = T / numtsteps;

  double D = 0.5 * sigma * sigma;
  double nu = r - q - 0.5 * sigma * sigma;
  double alpha = D / (dx * dx) - nu / (2 * dx);
  double beta = -2 * D / (dx * dx) - r;
  double gamma = D / (dx * dx) + nu / (2 * dx);

  const size_t num_nodes = numxsteps + 1; // j = 0 .. numxsteps

  std::vector<double> lower_diag(num_nodes - 1, -alpha * dt * 0.5);
  std::vector<double> main_diag(num_nodes, 1.0 - beta * dt * 0.5);
  std::vector<double> upper_diag(num_nodes - 1, -gamma * dt * 0.5);

  // Enforce Dirichlet boundary rows: u[0] = g_min, u[num_nodes - 1] = g_max
  main_diag[0] = 1.0;
  upper_diag[0] = 0.0;
  lower_diag[num_nodes - 2] = 0.0;
  main_diag[num_nodes - 1] = 1.0;

  std::vector<double> u_previous(num_nodes);

  for (size_t j = 0; j < num_nodes; j++) {
    double S = std::exp(xmin + j * dx);

    u_previous[j] = (type == OptionType::Call) ? std::max(S - K, 0.0)
                                               : std::max(K - S, 0.0);
  }

  std::vector<double> rhs(num_nodes);

  for (size_t i = 0; i < numtsteps; i++) {
    const double tau_next = (i + 1) * dt;
    rhs[0] = compute_gmin(type, xmin, K, r, sigma, tau_next, q);
    rhs[num_nodes - 1] = compute_gmax(type, xmax, K, r, sigma, tau_next, q);

    for (size_t j = 1; j < num_nodes - 1; j++) {
      rhs[j] = -lower_diag[j - 1] * u_previous[j - 1] +
               (2.0 - main_diag[j]) * u_previous[j] -
               upper_diag[j] * u_previous[j + 1];
    }

    u_previous = tridiagonal_solver(lower_diag, main_diag, upper_diag, rhs);
  }

  std::vector<double> spot_values(num_nodes);

  for (size_t j = 0; j < num_nodes; j++) {
    spot_values[j] = std::exp(xmin + j * dx);
  }

  return SpotValueCurve{spot_values, u_previous};
}
} // namespace black_scholes

} // namespace vol_engine
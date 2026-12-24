#include "vol_engine/black_scholes.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

namespace {

void compute_d1_d2(double &d1, double &d2, const double S, const double K,
                   const double r, const double sigma, const double T,
                   const double q = 0.0) {
  if (T <= 0.0 || sigma <= 0.0 || S <= 0.0 || K <= 0.0) {

    throw std::invalid_argument(
        "Invalid input parameters for d1 and d2 computation.");
  }
  d1 = (std::log(S / K) + (r - q + 0.5 * sigma * sigma) * T) /
       (sigma * std::sqrt(T));
  d2 = d1 - sigma * std::sqrt(T);
}

double norm_cdf(double x) { return 0.5 * std::erfc(-x / std::numbers::sqrt2); }

double norm_pdf(double x) {
  return (1.0 / std::sqrt(2.0 * std::numbers::pi)) * std::exp(-0.5 * x * x);
}

void validate_scalars(const double S, const double K, const double r,
                      const double sigma, const double T, const double q,
                      const char *err_msg) {
  if (!std::isfinite(S) || !std::isfinite(K) || !std::isfinite(r) ||
      !std::isfinite(sigma) || !std::isfinite(T) || !std::isfinite(q) ||
      T < 0.0 || sigma < 0.0 || S <= 0.0 || K <= 0.0) {
    throw std::invalid_argument(err_msg);
  }
}

void validate_and_extract(const vol_engine::Market &market, const double strike,
                          const double expiry, const uint32_t assetid,
                          const uint32_t marketid, const double calendar_time,
                          double &S, double &K, double &r, double &sigma,
                          double &T, double &q, const char *err_msg) {
  if (marketid != market.marketid) {
    throw std::invalid_argument("Option and Market IDs do not match.");
  }
  if (assetid >= market.assets.size()) {
    throw std::invalid_argument("Option asset ID is out of range.");
  }
  const vol_engine::Asset &asset = market.assets[assetid];
  S = asset.spot;
  K = strike;
  r = market.interest_rate;
  sigma = asset.volatility;
  T = expiry - calendar_time;
  q = asset.dividend_yield;
  validate_scalars(S, K, r, sigma, T, q, err_msg);
}

bool is_forward_atm(const double S_disc, const double K_disc) {
  return std::abs(S_disc - K_disc) <=
         16.0 * std::numeric_limits<double>::epsilon() * K_disc;
}

double degenerate_theta(const double sign, const double S_disc,
                        const double K_disc, const double r, const double sigma,
                        const double T, const double q) {
  if (is_forward_atm(S_disc, K_disc)) {
    if (T == 0.0) {
      return sigma == 0.0 ? std::numeric_limits<double>::quiet_NaN()
                          : -std::numeric_limits<double>::infinity();
    }
    const double diffusion =
        -S_disc * (sigma / std::sqrt(T)) /
        (2.0 * std::sqrt(2.0 * std::numbers::pi));
    const double carry = 0.5 * sign * (q * S_disc - r * K_disc);
    return diffusion + carry;
  }
  const bool itm = sign * (S_disc - K_disc) > 0.0;
  return itm ? sign * (q * S_disc - r * K_disc) : 0.0;
}

} // namespace

namespace vol_engine {

namespace black_scholes {

double price(const OptionType type, const double S, const double K,
             const double r, const double sigma, const double T,
             const double q) {
  validate_scalars(S, K, r, sigma, T, q,
                   "Invalid input parameters for price computation.");
  const double sign = (type == OptionType::Call) ? 1.0 : -1.0;
  const double S_disc = S * std::exp(-q * T);
  const double K_disc = K * std::exp(-r * T);

  if (std::sqrt(T) * sigma < 1e-14) {
    return std::max(sign * (S_disc - K_disc), 0.0);
  }

  double d1, d2;
  compute_d1_d2(d1, d2, S, K, r, sigma, T, q);
  return sign * (S_disc * norm_cdf(sign * d1) - K_disc * norm_cdf(sign * d2));
}

double delta(const OptionType type, const double S, const double K,
             const double r, const double sigma, const double T,
             const double q) {
  validate_scalars(S, K, r, sigma, T, q,
                   "Invalid input parameters for delta computation.");
  const double sign = (type == OptionType::Call) ? 1.0 : -1.0;
  const double eq = std::exp(-q * T);
  const double S_disc = S * eq;
  const double K_disc = K * std::exp(-r * T);

  if (std::sqrt(T) * sigma < 1e-14) {
    if (is_forward_atm(S_disc, K_disc)) {
      return 0.5 * sign * eq;
    }
    return (sign * (S_disc - K_disc) > 0.0) ? sign * eq : 0.0;
  }

  double d1, d2;
  compute_d1_d2(d1, d2, S, K, r, sigma, T, q);
  return sign * eq * norm_cdf(sign * d1);
}

double gamma(const double S, const double K, const double r, const double sigma,
             const double T, const double q) {
  validate_scalars(S, K, r, sigma, T, q,
                   "Invalid input parameters for gamma computation.");
  const double eq = std::exp(-q * T);
  const double S_disc = S * eq;
  const double K_disc = K * std::exp(-r * T);
  const double total_vol = sigma * std::sqrt(T);

  if (total_vol < 1e-14) {
    return is_forward_atm(S_disc, K_disc)
               ? std::numeric_limits<double>::infinity()
               : 0.0;
  }

  double d1, d2;
  compute_d1_d2(d1, d2, S, K, r, sigma, T, q);
  return eq * norm_pdf(d1) / (S * total_vol);
}

double vega(const double S, const double K, const double r, const double sigma,
            const double T, const double q) {
  validate_scalars(S, K, r, sigma, T, q,
                   "Invalid input parameters for vega computation.");
  const double S_disc = S * std::exp(-q * T);
  const double K_disc = K * std::exp(-r * T);
  const double sqrt_T = std::sqrt(T);

  if (sigma * sqrt_T < 1e-14) {
    return is_forward_atm(S_disc, K_disc)
               ? S_disc * std::sqrt(T / (2.0 * std::numbers::pi))
               : 0.0;
  }

  double d1, d2;
  compute_d1_d2(d1, d2, S, K, r, sigma, T, q);
  return S_disc * norm_pdf(d1) * sqrt_T;
}

double theta(const OptionType type, const double S, const double K,
             const double r, const double sigma, const double T,
             const double q) {
  validate_scalars(S, K, r, sigma, T, q,
                   "Invalid input parameters for theta computation.");
  const double sign = (type == OptionType::Call) ? 1.0 : -1.0;
  const double S_disc = S * std::exp(-q * T);
  const double K_disc = K * std::exp(-r * T);
  const double sqrt_T = std::sqrt(T);

  if (sigma * sqrt_T < 1e-14) {
    return degenerate_theta(sign, S_disc, K_disc, r, sigma, T, q);
  }

  double d1, d2;
  compute_d1_d2(d1, d2, S, K, r, sigma, T, q);
  return -S_disc * norm_pdf(d1) * sigma / (2.0 * sqrt_T) -
         sign * r * K_disc * norm_cdf(sign * d2) +
         sign * q * S_disc * norm_cdf(sign * d1);
}

Greeks greeks(const OptionType type, const double S, const double K,
              const double r, const double sigma, const double T,
              const double q) {
  validate_scalars(S, K, r, sigma, T, q,
                   "Invalid input parameters for Greeks computation.");
  const double sign = (type == OptionType::Call) ? 1.0 : -1.0;
  const double eq = std::exp(-q * T);
  const double S_disc = S * eq;
  const double K_disc = K * std::exp(-r * T);
  const double sqrt_T = std::sqrt(T);
  const double total_vol = sigma * sqrt_T;

  if (total_vol < 1e-14) {
    if (is_forward_atm(S_disc, K_disc)) {
      return Greeks{0.5 * sign * eq, std::numeric_limits<double>::infinity(),
                    S_disc * std::sqrt(T / (2.0 * std::numbers::pi)),
                    degenerate_theta(sign, S_disc, K_disc, r, sigma, T, q)};
    }
    const bool itm = sign * (S_disc - K_disc) > 0.0;
    return Greeks{itm ? sign * eq : 0.0, 0.0, 0.0,
                  itm ? sign * (q * S_disc - r * K_disc) : 0.0};
  }

  double d1, d2;
  compute_d1_d2(d1, d2, S, K, r, sigma, T, q);
  const double pdf_d1 = norm_pdf(d1);
  const double cdf_d1 = norm_cdf(sign * d1);
  const double cdf_d2 = norm_cdf(sign * d2);
  return Greeks{sign * eq * cdf_d1, eq * pdf_d1 / (S * total_vol),
                S_disc * pdf_d1 * sqrt_T,
                -S_disc * pdf_d1 * sigma / (2.0 * sqrt_T) -
                    sign * r * K_disc * cdf_d2 + sign * q * S_disc * cdf_d1};
}

PricingResults price_and_greeks(const OptionType type, const double S,
                                const double K, const double r,
                                const double sigma, const double T,
                                const double q) {
  validate_scalars(S, K, r, sigma, T, q,
                   "Invalid input parameters for Greeks computation.");
  const double sign = (type == OptionType::Call) ? 1.0 : -1.0;
  const double eq = std::exp(-q * T);
  const double S_disc = S * eq;
  const double K_disc = K * std::exp(-r * T);
  const double sqrt_T = std::sqrt(T);
  const double total_vol = sigma * sqrt_T;

  if (total_vol < 1e-14) {
    const double opt_price = is_forward_atm(S_disc, K_disc)
                                 ? 0.0
                                 : std::max(sign * (S_disc - K_disc), 0.0);
    return PricingResults{.price = opt_price,
                          .greeks = greeks(type, S, K, r, sigma, T, q)};
  }

  double d1, d2;
  compute_d1_d2(d1, d2, S, K, r, sigma, T, q);
  const double pdf_d1 = norm_pdf(d1);
  const double cdf_d1 = norm_cdf(sign * d1);
  const double cdf_d2 = norm_cdf(sign * d2);
  return PricingResults{
      .price = sign * (S_disc * cdf_d1 - K_disc * cdf_d2),
      .greeks =
          Greeks{sign * eq * cdf_d1, eq * pdf_d1 / (S * total_vol),
                 S_disc * pdf_d1 * sqrt_T,
                 -S_disc * pdf_d1 * sigma / (2.0 * sqrt_T) -
                     sign * r * K_disc * cdf_d2 + sign * q * S_disc * cdf_d1}};
}

double price(const CallOption &option, const Market &market,
             const double calendar_time) {
  double S, K, r, sigma, T, q;
  validate_and_extract(market, option.strike, option.expiry, option.assetid,
                       option.marketid, calendar_time, S, K, r, sigma, T, q,
                       "Invalid input parameters for price computation.");
  return price(OptionType::Call, S, K, r, sigma, T, q);
}

double price(const PutOption &option, const Market &market,
             const double calendar_time) {
  double S, K, r, sigma, T, q;
  validate_and_extract(market, option.strike, option.expiry, option.assetid,
                       option.marketid, calendar_time, S, K, r, sigma, T, q,
                       "Invalid input parameters for price computation.");
  return price(OptionType::Put, S, K, r, sigma, T, q);
}

Greeks greeks(const CallOption &option, const Market &market,
              const double calendar_time) {
  double S, K, r, sigma, T, q;
  validate_and_extract(market, option.strike, option.expiry, option.assetid,
                       option.marketid, calendar_time, S, K, r, sigma, T, q,
                       "Invalid input parameters for Greeks computation.");
  return greeks(OptionType::Call, S, K, r, sigma, T, q);
}

Greeks greeks(const PutOption &option, const Market &market,
              const double calendar_time) {
  double S, K, r, sigma, T, q;
  validate_and_extract(market, option.strike, option.expiry, option.assetid,
                       option.marketid, calendar_time, S, K, r, sigma, T, q,
                       "Invalid input parameters for Greeks computation.");
  return greeks(OptionType::Put, S, K, r, sigma, T, q);
}

PricingResults price_and_greeks(const CallOption &option, const Market &market,
                                const double calendar_time) {
  double S, K, r, sigma, T, q;
  validate_and_extract(market, option.strike, option.expiry, option.assetid,
                       option.marketid, calendar_time, S, K, r, sigma, T, q,
                       "Invalid input parameters for Greeks computation.");
  return price_and_greeks(OptionType::Call, S, K, r, sigma, T, q);
}

PricingResults price_and_greeks(const PutOption &option, const Market &market,
                                const double calendar_time) {
  double S, K, r, sigma, T, q;
  validate_and_extract(market, option.strike, option.expiry, option.assetid,
                       option.marketid, calendar_time, S, K, r, sigma, T, q,
                       "Invalid input parameters for Greeks computation.");
  return price_and_greeks(OptionType::Put, S, K, r, sigma, T, q);
}

} // namespace black_scholes

SummaryStats compute_summary(const std::vector<double> &values) {
  if (values.size() < 2) {
    throw std::invalid_argument(
        "At least two finite observations are required.");
  }

  double sum = 0.0;
  for (double x : values) {
    if (!std::isfinite(x)) {
      throw std::invalid_argument("Input contains NaN or Inf.");
    }
    sum += x;
  }

  const double mean = sum / static_cast<double>(values.size());
  double sq_diff = 0.0;
  for (double x : values) {
    const double diff = x - mean;
    sq_diff += diff * diff;
  }

  const double variance = sq_diff / static_cast<double>(values.size() - 1);
  return SummaryStats{mean, variance};
}

} // namespace vol_engine

// namespace vol_engine
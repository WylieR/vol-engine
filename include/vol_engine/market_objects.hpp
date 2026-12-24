#pragma once

#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

namespace vol_engine {
enum struct OptionType { Call, Put };

struct CallOption {

  double strike;
  double expiry; // In years
  uint32_t assetid;
  uint32_t marketid;
};

struct PutOption {

  double strike;
  double expiry; // In years
  uint32_t assetid;
  uint32_t marketid;
};

struct Asset {
  double spot;
  double volatility;
  double dividend_yield; // Optional: For future extension, if needed
};

struct Market {

  std::vector<Asset> assets;
  std::unordered_map<std::string, uint32_t> assetmap;

  double interest_rate = 0.0;
  uint32_t marketid = 0;
};

void add_asset(Market &market, const std::string &name, double spot,
               double volatility, double dividend_yield = 0.0);
void update_asset(Market &market, const std::string &name, double spot,
                  double volatility, double dividend_yield = 0.0);

CallOption create_call_option(const Market &market,
                              const std::string &asset_name, double strike,
                              double maturity);
PutOption create_put_option(const Market &market, const std::string &asset_name,
                            double strike, double maturity);

} // namespace vol_engine
#include "vol_engine/market_objects.hpp"
#include <stdexcept>

namespace vol_engine {

void add_asset(Market &market, const std::string &name, double spot,
               double volatility, double dividend_yield) {

  if (market.assetmap.contains(name)) {
    throw std::invalid_argument("Asset name already exists in the market.");
  }

  uint32_t asset_id = static_cast<uint32_t>(market.assets.size());
  market.assets.push_back(Asset{.spot = spot,
                                .volatility = volatility,
                                .dividend_yield = dividend_yield});
  market.assetmap[name] = asset_id;
}

void update_asset(Market &market, const std::string &name, double spot,
                  double volatility, double dividend_yield) {

  if (auto it = market.assetmap.find(name); it != market.assetmap.end()) {
    uint32_t asset_id = it->second;
    market.assets[asset_id] = Asset{.spot = spot,
                                    .volatility = volatility,
                                    .dividend_yield = dividend_yield};
  } else {
    throw std::invalid_argument("Asset name not found in the market.");
  }
}

CallOption create_call_option(const Market &market,
                              const std::string &asset_name, double strike,
                              double expiry) {

  if (auto it = market.assetmap.find(asset_name); it != market.assetmap.end()) {
    uint32_t asset_id = it->second;
    return CallOption{.strike = strike,
                      .expiry = expiry,
                      .assetid = asset_id,
                      .marketid = market.marketid};
  } else {
    throw std::invalid_argument("Asset name not found in the market.");
  }
}

PutOption create_put_option(const Market &market, const std::string &asset_name,
                            double strike, double expiry) {

  if (auto it = market.assetmap.find(asset_name); it != market.assetmap.end()) {
    uint32_t asset_id = it->second;
    return PutOption{.strike = strike,
                     .expiry = expiry,
                     .assetid = asset_id,
                     .marketid = market.marketid};
  } else {
    throw std::invalid_argument("Asset name not found in the market.");
  }
}

} // namespace vol_engine
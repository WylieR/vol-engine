#pragma once

#include <stdexcept>
#include <vector>
#include "market_objects.hpp"

namespace vol_engine {

std::vector<double> tridiagonal_solver(const std::vector<double> &lower_diag,
                                       const std::vector<double> &main_diag,
                                       const std::vector<double> &upper_diag,
                                       const std::vector<double> &rhs);

    namespace black_scholes {

        struct SpotValueCurve {
            std::vector<double> spot_values;
            std::vector<double> option_prices;
        };


        SpotValueCurve solve_pde_crank_nicolson(const OptionType type, const double S0, const double K,
                                                      const double r, const double sigma,
                                                      const double T, const double q,
                                                      const size_t numtsteps,
                                                      const size_t numxsteps);
    } // namespace black_scholes

} // namespace vol_engine


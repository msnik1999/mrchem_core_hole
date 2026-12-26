/*
 * MRChem, a numerical real-space code for molecular electronic structure
 * calculations within the self-consistent field (SCF) approximations of quantum
 * chemistry (Hartree-Fock and Density Functional Theory).
 * Copyright (C) 2023 Stig Rune Jensen, Luca Frediani, Peter Wind and contributors.
 *
 * This file is part of MRChem.
 *
 * MRChem is free software: you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * MRChem is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License
 * along with MRChem.  If not, see <https://www.gnu.org/licenses/>.
 *
 * For information on the complete list of contributors to MRChem, see:
 * <https://mrchem.readthedocs.io/>
 */

#include "catch2/catch_all.hpp"

#include <vector>

#include "scf_solver/KAIN.h"

using namespace mrchem;

namespace kain_tests {

TEST_CASE("KAIN step noise", "[kain]") {
    const double prec = 1.0e-4;

    SECTION("long steps are kept while the SCF converges") {
        std::vector<double> steps;
        for (auto step : {5.3e-1, 3.6e-1, 1.3e-1, 1.4e-2, 7.9e-3, 3.9e-3}) {
            steps.push_back(step);
            REQUIRE_FALSE(is_kain_step_noise(steps, 10.0 * step, prec));
        }
    }
    SECTION("update as small as the precision") {
        std::vector<double> steps = {1.0e-1, 1.0e-2, 1.0e-3, 2.0e-4};
        REQUIRE(is_kain_step_noise(steps, 6.1e-4, prec));
        REQUIRE_FALSE(is_kain_step_noise(steps, 5.9e-4, prec));
    }
    SECTION("no progress above the precision") {
        std::vector<double> steps = {1.0e-1, 1.0e-2, 1.2e-3, 1.1e-3, 1.0e-3};
        REQUIRE_FALSE(is_kain_step_noise(steps, 1.0e-2, prec));
        steps.push_back(1.1e-3);
        REQUIRE(is_kain_step_noise(steps, 1.0e-2, prec));
        REQUIRE_FALSE(is_kain_step_noise(steps, 3.0e-3, prec));
    }
    SECTION("no progress far above the precision") {
        std::vector<double> steps = {1.0e-1, 9.0e-2, 9.5e-2, 1.0e-1, 9.0e-2};
        REQUIRE_FALSE(is_kain_step_noise(steps, 1.0, prec));
    }
    SECTION("no cycles") {
        REQUIRE_FALSE(is_kain_step_noise({}, 1.0, prec));
    }
}

} // namespace kain_tests

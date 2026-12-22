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

#include "ZoraOperator.h"

#include <MRCPP/Printer>
#include <MRCPP/Timer>

#include "qmoperators/QMPotential.h"
#include "qmoperators/zc_switch.h"
#include "utils/print_utils.h"
#include <string>

using mrcpp::Printer;
using mrcpp::Timer;

namespace mrchem {

ZoraOperator::ZoraOperator(QMPotential &vz, double c, double proj_prec, bool inverse) {
    Timer timer;
    double two_cc = 2.0 * c * c;

    std::shared_ptr<QMPotential> k = std::make_shared<QMPotential>(1);
    mrcpp::deep_copy(*k, vz);
    if (k->hasImag()) MSG_ERROR("Inverse of complex function in zora potential");
    if (k->hasReal()) {
        mrcpp::refine_grid(k->real(), 1);
        if (inverse) {
            k->real().map([two_cc](double val) { return (two_cc - val) / two_cc - 1.0; });
        } else {
            k->real().map([two_cc](double val) { return (val) / (two_cc - val); });
            // k->real().map([two_cc](double val) { return 1 / (two_cc/(val) - 1); }); //test debug massive memory usage of chi
        }
        int zc_raw = k->real().getNNodes();
        int zc_raw_lev = k->real().getDepth();
        if (zc_switch::chi_crop_abs()) {
            k->real().crop(proj_prec); // ZC_CHI_CROP=abs: the merge-base call (absolute)
        } else if (zc_switch::chi_crop_none()) {
            // ZC_CHI_CROP=none: keep the full refined chi (tip at the nucleus included)
        } else {
            k->real().crop(proj_prec, 1.0, false); // relative crop: an absolute crop at proj_prec wipes chi at prec 1e-4
        }
        if (zc_switch::nodes() and mrcpp::mpi::grand_master())
            zc_probe::emit(std::string("ZCP|chi|op=") + (inverse ? "chi_inv" : "chi") + "|crop=" + (zc_switch::chi_crop_abs() ? "abs" : zc_switch::chi_crop_none() ? "none" : "rel") + "|prec=" + zc_probe::num(proj_prec) +
                           "|raw=" + std::to_string(zc_raw) + "|rawlev=" + std::to_string(zc_raw_lev) + "|nodes=" + std::to_string(k->real().getNNodes()) +
                           "|lev=" + std::to_string(k->real().getDepth()) + "|norm=" + zc_probe::num(std::sqrt(k->real().getSquareNorm())));
    }

    RankZeroOperator &chi = (*this);
    chi = k;
    if (inverse) {
        chi.name() = "chi_inv";
    } else {
        chi.name() = "chi";
    }
    print_utils::qmfunction(2, "ZORA operator (" + chi.name() + ")", *k, timer);
}

/**
 * @brief Constructor for ZoraOperator used to construct an atomic zora operator
 * @param relativisticDampening shared pointer to QMPotential that contains the precompouted kappa function
 * @param name name of the operator should be either "kappa" or "kappa_inv"
 */
ZoraOperator::ZoraOperator(std::shared_ptr<QMPotential> relativisticDampening, std::string name) {
    RankZeroOperator &kappa = (*this);
    kappa = relativisticDampening;
    kappa.name() = name;
}

} // namespace mrchem

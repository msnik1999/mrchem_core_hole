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

#pragma once

/** @file zc_switch.h
 *
 * Runtime experiment switches X-switches of the zora-convergence investigation (probe scaffold only, never
 * part of a fix). Environment variables, read once per process; unset = branch behaviour:
 *   ZC_CHI_CROP=abs  ZoraOperator crops chi and kappa^-1 - 1 absolutely, crop(proj_prec), as the merge-base did
 *   ZC_QMPOT=base    QMPotential::calc multiplies as the merge-base did: no deep copy of V, maxIter = adap_build
 *                    (2c: the same bounded tree multiply per spinor component)
 *   ZC_NODES=1       print "ZCP|chi" and "ZCP|qmpot" lines with node counts and depths (print only)
 */

#include <cmath>
#include <cstdlib>
#include <cstring>

#include "scf_solver/zc_probe.h"

namespace mrchem {
namespace zc_switch {

inline bool env_is(const char *name, const char *value) {
    const char *e = std::getenv(name);
    return e != nullptr and std::strcmp(e, value) == 0;
}

inline bool chi_crop_abs() {
    static const bool on = env_is("ZC_CHI_CROP", "abs");
    return on;
}

inline bool chi_crop_none() {
    static const bool on = env_is("ZC_CHI_CROP", "none");
    return on;
}

inline bool qmpot_base() {
    static const bool on = env_is("ZC_QMPOT", "base");
    return on;
}

inline bool nodes() {
    static const bool on = env_is("ZC_NODES", "1");
    return on;
}

/** @brief One line per active switch, on the grand master; call once at program start */
inline void announce() {
    if (not mrcpp::mpi::grand_master()) return;
    if (chi_crop_abs()) zc_probe::emit("ZCP|switch|ZC_CHI_CROP=abs|chi and kappa_inv cropped absolutely (merge-base)");
    if (chi_crop_none()) zc_probe::emit("ZCP|switch|ZC_CHI_CROP=none|chi and kappa_inv not cropped");
    if (qmpot_base()) zc_probe::emit("ZCP|switch|ZC_QMPOT=base|QMPotential::calc: maxIter=adap_build, no deep copy of V (merge-base)");
    if (nodes()) zc_probe::emit("ZCP|switch|ZC_NODES=1|node counts of chi and of potential products");
}

/** @brief Finest depth over the components of a function (0 if it has no tree) */
inline int depth(const mrcpp::CompFunction<3> &f) {
    int d = 0;
    for (int c = 0; c < f.Ncomp() and c < 4; c++) {
        if (not zc_probe::has_tree(f, c)) continue;
        int dc = f.isreal() ? f.CompD[c]->getDepth() : f.CompC[c]->getDepth();
        d = (dc > d) ? dc : d;
    }
    return d;
}

} // namespace zc_switch
} // namespace mrchem

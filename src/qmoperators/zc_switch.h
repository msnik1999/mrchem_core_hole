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
 *   ZC_NO_DIAG=1     no Fock diagonalization at all: initial energy (driver) and SCF cycles (needDiagonalization)
 *   ZC_DIAG_FULLF=1  orbital::diagonalize returns F = U^H F0 U for the full U (the alpha-beta block of F is
 *                    transformed too; default: only the diagonal spin blocks are replaced by eigenvalues)
 *   ZC_ROT_OOP=1     in-place rotations of orbital::diagonalize/orthonormalize: the output slots get c1 = 1 before
 *                    mrcpp::rotate(copy, U, Phi) (= out-of-place semantics; default keeps the stale c1, U3-c01)
 *   ZC_MW=1          print "ZCP|mw" lines in the mw guess reader: c1, tree norms of the file orbital and the
 *                    projected orbital, and the norm of their difference per component (print only)
 * Trial remedies (X-remedies.md), ZORA only:
 *   ZC_2C_DERIV=abgv_00|abgv_55|bspline|ph
 *                    derivative operator for every derivative of the ZORA chi term: 2c Helmholtz argument (both
 *                    (sigma.p) of (sigma.p)chi(sigma.p)), kappa^-1 argument (grad chi and p of termOne, SO term),
 *                    ZORA term of the Fock matrix and of the kinetic energy; the NR term 1/2 p^2 keeps
 *                    Derivatives.kinetic. A 1c ZORA run is switched as well (same call sites).
 *   ZC_2C_FORM=kinv  2c Helmholtz argument in the kappa^-1 form of the 1c path (buildHelmholtzArgumentZORA incl. its
 *                    spin-orbit term 1/2 i sigma.((p chi) x p)) instead of 1/2 (sigma.p)chi(sigma.p) (Compact)
 */

#include <cmath>
#include <cstdlib>
#include <cstring>
#include <string>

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

inline bool no_diag() {
    static const bool on = env_is("ZC_NO_DIAG", "1");
    return on;
}

inline bool diag_fullf() {
    static const bool on = env_is("ZC_DIAG_FULLF", "1");
    return on;
}

inline bool rot_oop() {
    static const bool on = env_is("ZC_ROT_OOP", "1");
    return on;
}

inline bool mw() {
    static const bool on = env_is("ZC_MW", "1");
    return on;
}

/** @brief ZC_2C_DERIV value, empty if unset (the operator is built in FockBuilder.cpp) */
inline const std::string &deriv_2c() {
    static const std::string name = (std::getenv("ZC_2C_DERIV") != nullptr) ? std::getenv("ZC_2C_DERIV") : "";
    return name;
}

inline bool form_2c_kinv() {
    static const bool on = env_is("ZC_2C_FORM", "kinv");
    return on;
}

/** @brief In-place rotation Phi <- Phi U; ZC_ROT_OOP=1 resets the output prefactors c1 first (see header) */
inline void rotate_inplace(mrcpp::CompFunctionVector &Phi, const ComplexMatrix &U, double prec) {
    if (not rot_oop()) return mrcpp::rotate(Phi, U, prec);
    mrcpp::CompFunctionVector Psi(Phi.size());
    for (int i = 0; i < Phi.size(); i++) {
        Psi[i] = Phi[i].paramCopy();
        mrcpp::deep_copy(Psi[i], Phi[i]);
    }
    for (int i = 0; i < Phi.size(); i++)
        for (int q = 0; q < 4; q++) Phi[i].func_ptr->data.c1[q] = {1.0, 0.0};
    mrcpp::rotate(Psi, U, Phi, prec);
}

/** @brief One line per active switch, on the grand master; call once at program start */
inline void announce() {
    if (not mrcpp::mpi::grand_master()) return;
    if (chi_crop_abs()) zc_probe::emit("ZCP|switch|ZC_CHI_CROP=abs|chi and kappa_inv cropped absolutely (merge-base)");
    if (chi_crop_none()) zc_probe::emit("ZCP|switch|ZC_CHI_CROP=none|chi and kappa_inv not cropped");
    if (qmpot_base()) zc_probe::emit("ZCP|switch|ZC_QMPOT=base|QMPotential::calc: maxIter=adap_build, no deep copy of V (merge-base)");
    if (nodes()) zc_probe::emit("ZCP|switch|ZC_NODES=1|node counts of chi and of potential products");
    if (no_diag()) zc_probe::emit("ZCP|switch|ZC_NO_DIAG=1|no Fock diagonalization (initial energy and SCF cycles)");
    if (diag_fullf()) zc_probe::emit("ZCP|switch|ZC_DIAG_FULLF=1|diagonalize: F = U^H F0 U incl. the alpha-beta block");
    if (rot_oop()) zc_probe::emit("ZCP|switch|ZC_ROT_OOP=1|in-place rotate with c1 of the output reset to 1");
    if (mw()) zc_probe::emit("ZCP|switch|ZC_MW=1|mw reader: c1 and tree norms, file vs projected");
    if (not deriv_2c().empty()) zc_probe::emit("ZCP|switch|ZC_2C_DERIV=" + deriv_2c() + "|derivative of the ZORA chi term (Helmholtz argument, Fock matrix, energy)");
    if (form_2c_kinv()) zc_probe::emit("ZCP|switch|ZC_2C_FORM=kinv|2c Helmholtz argument in the kappa^-1 form with explicit SO term");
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

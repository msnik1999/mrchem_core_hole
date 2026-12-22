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

/** @file zc_probe.h
 *
 * Print-only probe P1 of the zora-convergence investigation (probe scaffold only, never part of a fix).
 * All lines start with "ZCP|" and are read by project/tools/zc_cycles.py. Nothing here changes the
 * orbitals, the Fock matrix or any other state: matrices are copied, trees are only read (one conjugate
 * flag is flipped and restored around a dot product).
 *
 * MPI: fock() prints on the grand master only (the Fock matrix is the same on every rank); orbitals()
 * prints rank-local values of the orbitals a rank owns, on lines tagged with the rank, on every rank;
 * kramers() runs only with one worker. No collectives are added.
 */

#include <cstdio>
#include <string>
#include <vector>

#include <Eigen/Eigenvalues>
#include <Eigen/SVD>

#include <MRCPP/MWFunctions>
#include <MRCPP/Parallel>

#include "mrchem.h"
#include "qmfunctions/Orbital.h"

namespace mrchem {
namespace zc_probe {

inline std::string list(const DoubleVector &v) {
    std::string s;
    char buf[40];
    for (int i = 0; i < v.size(); i++) {
        std::snprintf(buf, sizeof(buf), "%s%.13e", (i > 0) ? "," : "", v(i));
        s += buf;
    }
    return s;
}

/** @brief Square norm of the tree of component c, without the prefactor c1; -1 if there is no tree */
inline double tree_sqnorm(const mrcpp::CompFunction<3> &phi, int c) {
    if (phi.isreal() and phi.CompD[c] != nullptr) return phi.CompD[c]->getSquareNorm();
    if (phi.iscomplex() and phi.CompC[c] != nullptr) return phi.CompC[c]->getSquareNorm();
    return -1.0;
}

/** @brief One line per owned orbital: prefactors c1 and tree square norms of both components */
inline void orbitals(const char *set, int iter, OrbitalVector &Phi) {
    for (int i = 0; i < Phi.size(); i++) {
        if (not mrcpp::mpi::my_func(i)) continue;
        mrcpp::CompFunction<3> &phi = Phi[i];
        const auto &d = phi.func_ptr->data;
        std::printf("ZCP|orb|set=%s|iter=%d|rank=%d|orb=%d|spin=%d|ncomp=%d|cplx=%d|conj=%d|nodes=%d", set, iter, mrcpp::mpi::wrk_rank, i, d.n1[0], d.Ncomp, d.iscomplex, d.conj, phi.getNNodes());
        double tot = 0.0;
        for (int c = 0; c < d.Ncomp and c < 4; c++) {
            double n = tree_sqnorm(phi, c);
            if (n > 0.0) tot += std::norm(d.c1[c]) * n;
            std::printf("|c1re%d=%.17g|c1im%d=%.17g|tn%d=%.17e", c, d.c1[c].real(), c, d.c1[c].imag(), c, n);
        }
        std::printf("|sqnorm=%.17e\n", tot);
    }
    std::fflush(stdout);
}

/** @brief Eigenvalues of the full Fock matrix and of its spin blocks (as the code diagonalises it) */
inline void fock(int iter, OrbitalVector &Phi, const ComplexMatrix &F_mat) {
    if (not mrcpp::mpi::grand_master()) return;
    int N = F_mat.rows();
    if (N == 0 or N != Phi.size()) return;
    ComplexMatrix F = 0.5 * (F_mat + F_mat.adjoint());
    Eigen::SelfAdjointEigenSolver<ComplexMatrix> es(F, Eigen::EigenvaluesOnly);
    DoubleVector diag = F.real().diagonal();
    std::printf("ZCP|feig|iter=%d|n=%d|antiherm=%.3e|e=%s\n", iter, N, (F_mat - F_mat.adjoint()).norm(), list(es.eigenvalues()).c_str());
    std::printf("ZCP|fdiag|iter=%d|n=%d|d=%s\n", iter, N, list(diag).c_str());
    std::vector<int> ia, ib;
    for (int s : {SPIN::Paired, SPIN::Alpha, SPIN::Beta}) {
        std::vector<int> idx;
        for (int i = 0; i < N; i++)
            if (Phi[i].func_ptr->data.n1[0] == s) idx.push_back(i);
        if (s == SPIN::Alpha) ia = idx;
        if (s == SPIN::Beta) ib = idx;
        int n = idx.size();
        if (n == 0) continue;
        ComplexMatrix B(n, n);
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) B(i, j) = F(idx[i], idx[j]);
        Eigen::SelfAdjointEigenSolver<ComplexMatrix> bs(B, Eigen::EigenvaluesOnly);
        std::printf("ZCP|fblock|iter=%d|spin=%c|n=%d|e=%s\n", iter, (s == SPIN::Paired) ? 'p' : ((s == SPIN::Alpha) ? 'a' : 'b'), n, list(bs.eigenvalues()).c_str());
    }
    double ab = 0.0;
    for (int i : ia)
        for (int j : ib) ab += std::norm(F(i, j));
    std::printf("ZCP|fab|iter=%d|na=%d|nb=%d|frob=%.13e\n", iter, (int)ia.size(), (int)ib.size(), std::sqrt(ab));
    std::fflush(stdout);
}

/** @brief Eigenvalues of the Fock matrix that the solver carries into the next cycle
 *
 * Printed after the rotation step (diagonalize/localize). A unitary rotation of the orbitals leaves the
 * eigenvalues of the Fock matrix unchanged, so this line must repeat the feig line of the same cycle.
 */
inline void carried(int iter, const ComplexMatrix &F_mat) {
    if (not mrcpp::mpi::grand_master()) return;
    if (F_mat.rows() == 0) return;
    ComplexMatrix F = 0.5 * (F_mat + F_mat.adjoint());
    Eigen::SelfAdjointEigenSolver<ComplexMatrix> es(F, Eigen::EigenvaluesOnly);
    std::printf("ZCP|fcarry|iter=%d|n=%d|antiherm=%.3e|e=%s\n", iter, (int)F_mat.rows(), (F_mat - F_mat.adjoint()).norm(), list(es.eigenvalues()).c_str());
    std::fflush(stdout);
}

/** @brief c1_A c1_B int t_A(r) t_B(r) dr for components ca of A and cb of B, WITHOUT complex conjugation */
inline ComplexDouble bilinear(mrcpp::CompFunction<3> &A, int ca, mrcpp::CompFunction<3> &B, int cb) {
    ComplexDouble v = 0.0;
    if (A.isreal()) {
        if (A.CompD[ca] == nullptr) return 0.0;
        if (B.isreal()) {
            if (B.CompD[cb] == nullptr) return 0.0;
            v = mrcpp::dot(*A.CompD[ca], *B.CompD[cb]);
        } else {
            if (B.CompC[cb] == nullptr) return 0.0;
            v = mrcpp::dot(*A.CompD[ca], *B.CompC[cb]);
        }
    } else {
        if (A.CompC[ca] == nullptr) return 0.0;
        if (B.isreal() and B.CompD[cb] == nullptr) return 0.0;
        if (B.iscomplex() and B.CompC[cb] == nullptr) return 0.0;
        auto &bra = *A.CompC[ca];
        bool cj = bra.conjugate();
        bra.setConjugate(not cj); // dot conjugates the bra: flip, integrate, restore
        if (B.isreal()) {
            v = mrcpp::dot(bra, *B.CompD[cb]);
        } else {
            v = mrcpp::dot(bra, *B.CompC[cb]);
        }
        bra.setConjugate(cj);
    }
    return A.func_ptr->data.c1[ca] * B.func_ptr->data.c1[cb] * v;
}

/** @brief Time-reversal structure of the occupied spinors: B_ab = <phi_a|K phi_b>, K = -i sigma_y conj
 *
 * K phi = (-phi_1^*, phi_0^*), so B_ab = conj(-I(a0,b1) + I(a1,b0)) with the bilinear integrals I.
 * B is antisymmetric. All singular values of B equal to 1: the occupied space is invariant under K.
 * All singular values of the alpha-row/beta-column block equal to 1: K maps the nominal beta set onto
 * the span of the nominal alpha set. diagmax (must be 0) and asym (|B + B^T|, must be ~0) check the probe.
 */
inline void kramers(int iter, OrbitalVector &Phi) {
    if (not mrcpp::mpi::grand_master()) return;
    int N = Phi.size();
    if (N == 0 or Phi[0].Ncomp() < 2) return;
    if (mrcpp::mpi::wrk_size > 1) {
        std::printf("ZCP|kramers|iter=%d|skipped=mpi\n", iter);
        return;
    }
    for (int i = 0; i < N; i++) {
        if (Phi[i].conj() or Phi[i].Ncomp() != 2) {
            std::printf("ZCP|kramers|iter=%d|skipped=conj_or_ncomp|orb=%d\n", iter, i);
            return;
        }
    }
    ComplexMatrix B(N, N);
    for (int a = 0; a < N; a++)
        for (int b = 0; b < N; b++) B(a, b) = std::conj(-bilinear(Phi[a], 0, Phi[b], 1) + bilinear(Phi[a], 1, Phi[b], 0));
    std::vector<int> ia, ib;
    for (int i = 0; i < N; i++) {
        if (Phi[i].func_ptr->data.n1[0] == SPIN::Alpha) ia.push_back(i);
        if (Phi[i].func_ptr->data.n1[0] == SPIN::Beta) ib.push_back(i);
    }
    Eigen::JacobiSVD<ComplexMatrix> svd(B);
    DoubleVector sv = svd.singularValues();
    std::printf("ZCP|kramers|iter=%d|n=%d|diagmax=%.3e|asym=%.3e|sv=%s\n", iter, N, B.diagonal().cwiseAbs().maxCoeff(), (B + B.transpose()).norm(), list(sv).c_str());
    if (not ia.empty() and not ib.empty()) {
        ComplexMatrix M(ia.size(), ib.size());
        for (int i = 0; i < ia.size(); i++)
            for (int j = 0; j < ib.size(); j++) M(i, j) = B(ia[i], ib[j]);
        Eigen::JacobiSVD<ComplexMatrix> svd_ab(M);
        DoubleVector sv_ab = svd_ab.singularValues();
        std::printf("ZCP|kramers_ab|iter=%d|na=%d|nb=%d|sv=%s\n", iter, (int)ia.size(), (int)ib.size(), list(sv_ab).c_str());
    }
    std::fflush(stdout);
}

/** @brief All per-cycle lines for the current orbitals and Fock matrix */
inline void cycle(int iter, OrbitalVector &Phi, const ComplexMatrix &F_mat) {
    fock(iter, Phi, F_mat);
    orbitals("phi", iter, Phi);
    kramers(iter, Phi);
}

} // namespace zc_probe
} // namespace mrchem

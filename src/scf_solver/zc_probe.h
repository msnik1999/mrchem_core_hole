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
 * Output: every line is written with one fwrite and flushed, and stays below 512 bytes (the largest pipe
 * write macOS keeps in one piece), so lines of different MPI ranks cannot be spliced. Lists are split into
 * lines of at most 12 values with the fields n=<total>|off=<index of the first value>. Numbers are %.17g.
 *
 * MPI: spectrum() and matrix() print on the grand master only (the Fock matrix is the same on every
 * rank); orbitals() prints rank-local values of the orbitals a rank owns, on lines tagged with the rank,
 * on every rank; kramers() runs only with one worker. No collectives are added.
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

/** @brief Write one probe line in a single write and flush it */
inline void emit(const std::string &line) {
    std::string s = line + "\n";
    std::fwrite(s.data(), 1, s.size(), stdout);
    std::fflush(stdout);
}

inline std::string num(double x) {
    char buf[40];
    std::snprintf(buf, sizeof(buf), "%.17g", x);
    return buf;
}

/** @brief Lines "<head>|n=<N>|off=<k>|<key>=v,v,..." with at most 12 values each */
inline void emit_list(const std::string &head, const char *key, const DoubleVector &v) {
    int N = v.size();
    for (int off = 0; off < N or off == 0; off += 12) {
        std::string s = head + "|n=" + std::to_string(N) + "|off=" + std::to_string(off) + "|" + key + "=";
        for (int i = off; i < N and i < off + 12; i++) s += ((i > off) ? "," : "") + num(v(i));
        emit(s);
    }
}

/** @brief True if component c has a tree of the kind the function claims (real or complex) */
inline bool has_tree(const mrcpp::CompFunction<3> &phi, int c) {
    if (phi.isreal()) return phi.CompD[c] != nullptr;
    if (phi.iscomplex()) return phi.CompC[c] != nullptr;
    return false;
}

/** @brief Square norm of the tree of component c, without the prefactor c1 (-1: not computed); call only if has_tree */
inline double tree_sqnorm(const mrcpp::CompFunction<3> &phi, int c) {
    return phi.isreal() ? phi.CompD[c]->getSquareNorm() : phi.CompC[c]->getSquareNorm();
}

/** @brief Indices of the orbitals with spin label s */
inline std::vector<int> spin_idx(OrbitalVector &Phi, int s) {
    std::vector<int> idx;
    for (int i = 0; i < Phi.size(); i++)
        if (Phi[i].func_ptr->data.n1[0] == s) idx.push_back(i);
    return idx;
}

/** @brief Per owned orbital: one "orb" line (metadata, square norm incl. c1) and one "orbc" line per component
 *         (prefactor c1, tree present, tree square norm without c1)
 */
inline void orbitals(const char *set, int iter, OrbitalVector &Phi) {
    for (int i = 0; i < Phi.size(); i++) {
        if (not mrcpp::mpi::my_func(Phi[i])) continue;
        mrcpp::CompFunction<3> &phi = Phi[i];
        const auto &d = phi.func_ptr->data;
        std::string id = std::string("|set=") + set + "|iter=" + std::to_string(iter) + "|rank=" + std::to_string(mrcpp::mpi::wrk_rank) + "|orb=" + std::to_string(i);
        double tot = 0.0;
        for (int c = 0; c < d.Ncomp and c < 4; c++) {
            bool tree = has_tree(phi, c);
            double n = tree ? tree_sqnorm(phi, c) : 0.0;
            if (n > 0.0) tot += std::norm(d.c1[c]) * n;
            emit("ZCP|orbc" + id + "|c=" + std::to_string(c) + "|c1re=" + num(d.c1[c].real()) + "|c1im=" + num(d.c1[c].imag()) + "|tree=" + std::to_string(tree) + "|tn=" + num(n));
        }
        emit("ZCP|orb" + id + "|spin=" + std::to_string(d.n1[0]) + "|ncomp=" + std::to_string(d.Ncomp) + "|cplx=" + std::to_string(d.iscomplex) + "|conj=" + std::to_string(d.conj) +
             "|nodes=" + std::to_string(phi.getNNodes()) + "|sqnorm=" + num(tot));
    }
}

/** @brief Eigenvalues of the Hermitian part of a Fock matrix, and the norm of its anti-Hermitian part
 *
 * tag "feig": the matrix the cycle works with. tag "fcarry": the matrix the solver keeps after the
 * rotation step. After orbital::diagonalize the two differ by construction (non-unitary Loewdin step,
 * off-diagonal spin-label blocks not rotated); without a rotation they are the same matrix.
 */
inline void spectrum(const char *tag, int iter, const ComplexMatrix &F_mat) {
    if (not mrcpp::mpi::grand_master() or F_mat.rows() == 0) return;
    ComplexMatrix F = 0.5 * (F_mat + F_mat.adjoint());
    Eigen::SelfAdjointEigenSolver<ComplexMatrix> es(F, Eigen::EigenvaluesOnly);
    emit_list(std::string("ZCP|") + tag + "|iter=" + std::to_string(iter) + "|antiherm=" + num((F_mat - F_mat.adjoint()).norm()), "e", es.eigenvalues());
}

/** @brief Full matrix as printed rows (real and imaginary parts), for N <= 40 only: tag "fmat" or "fcmat" */
inline void matrix(const char *tag, int iter, const ComplexMatrix &F_mat) {
    if (not mrcpp::mpi::grand_master() or F_mat.rows() == 0 or F_mat.rows() > 40) return;
    for (int i = 0; i < F_mat.rows(); i++) {
        std::string head = std::string("ZCP|") + tag + "|iter=" + std::to_string(iter) + "|row=" + std::to_string(i);
        emit_list(head + "|part=re", "v", F_mat.row(i).real().transpose());
        emit_list(head + "|part=im", "v", F_mat.row(i).imag().transpose());
    }
}

/** @brief Fock matrix of the cycle: full spectrum, diagonal, eigenvalues of the spin-label blocks of its
 *         Hermitian part, and the Frobenius norm of the alpha-beta block
 */
inline void fock(int iter, OrbitalVector &Phi, const ComplexMatrix &F_mat) {
    if (not mrcpp::mpi::grand_master()) return;
    int N = F_mat.rows();
    if (N == 0 or N != Phi.size()) return;
    std::string it = "|iter=" + std::to_string(iter);
    spectrum("feig", iter, F_mat);
    matrix("fmat", iter, F_mat);
    ComplexMatrix F = 0.5 * (F_mat + F_mat.adjoint());
    emit_list("ZCP|fdiag" + it, "d", F.real().diagonal());
    for (int s : {SPIN::Paired, SPIN::Alpha, SPIN::Beta}) {
        std::vector<int> idx = spin_idx(Phi, s);
        if (idx.empty()) continue;
        ComplexMatrix B = F(idx, idx);
        Eigen::SelfAdjointEigenSolver<ComplexMatrix> bs(B, Eigen::EigenvaluesOnly);
        emit_list("ZCP|fblock" + it + "|spin=" + ((s == SPIN::Paired) ? "p" : ((s == SPIN::Alpha) ? "a" : "b")), "e", bs.eigenvalues());
    }
    std::vector<int> ia = spin_idx(Phi, SPIN::Alpha), ib = spin_idx(Phi, SPIN::Beta);
    double ab = (ia.empty() or ib.empty()) ? 0.0 : ComplexMatrix(F(ia, ib)).norm();
    emit("ZCP|fab" + it + "|na=" + std::to_string(ia.size()) + "|nb=" + std::to_string(ib.size()) + "|frob=" + num(ab));
}

/** @brief The Fock matrix that the solver carries into the next cycle (after diagonalize/localize) */
inline void carried(int iter, const ComplexMatrix &F_mat) {
    spectrum("fcarry", iter, F_mat);
    matrix("fcmat", iter, F_mat);
}

/** @brief c1_A c1_B int t_A(r) t_B(r) dr for components ca of A and cb of B, WITHOUT complex conjugation */
inline ComplexDouble bilinear(mrcpp::CompFunction<3> &A, int ca, mrcpp::CompFunction<3> &B, int cb) {
    if (not has_tree(A, ca) or not has_tree(B, cb)) return 0.0;
    ComplexDouble v = 0.0;
    if (A.isreal()) {
        v = B.isreal() ? ComplexDouble(mrcpp::dot(*A.CompD[ca], *B.CompD[cb])) : mrcpp::dot(*A.CompD[ca], *B.CompC[cb]);
    } else {
        auto &bra = *A.CompC[ca];
        bool cj = bra.conjugate();
        bra.setConjugate(not cj); // dot conjugates the bra: flip, integrate, restore
        v = B.isreal() ? mrcpp::dot(bra, *B.CompD[cb]) : mrcpp::dot(bra, *B.CompC[cb]);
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
    std::string it = "|iter=" + std::to_string(iter);
    if (mrcpp::mpi::wrk_size > 1) return emit("ZCP|kramers" + it + "|skipped=mpi");
    for (int i = 0; i < N; i++)
        if (Phi[i].conj() or Phi[i].Ncomp() != 2) return emit("ZCP|kramers" + it + "|skipped=conj_or_ncomp|orb=" + std::to_string(i));
    ComplexMatrix B(N, N);
    for (int a = 0; a < N; a++)
        for (int b = 0; b < N; b++) B(a, b) = std::conj(-bilinear(Phi[a], 0, Phi[b], 1) + bilinear(Phi[a], 1, Phi[b], 0));
    Eigen::JacobiSVD<ComplexMatrix> svd(B);
    emit_list("ZCP|kramers" + it + "|diagmax=" + num(B.diagonal().cwiseAbs().maxCoeff()) + "|asym=" + num((B + B.transpose()).norm()), "sv", svd.singularValues());
    std::vector<int> ia = spin_idx(Phi, SPIN::Alpha), ib = spin_idx(Phi, SPIN::Beta);
    if (ia.empty() or ib.empty()) return;
    ComplexMatrix M = B(ia, ib);
    Eigen::JacobiSVD<ComplexMatrix> svd_ab(M);
    emit_list("ZCP|kramers_ab" + it + "|na=" + std::to_string(ia.size()) + "|nb=" + std::to_string(ib.size()), "sv", svd_ab.singularValues());
}

/** @brief All per-cycle lines for the current orbitals and Fock matrix */
inline void cycle(int iter, OrbitalVector &Phi, const ComplexMatrix &F_mat) {
    fock(iter, Phi, F_mat);
    orbitals("phi", iter, Phi);
    kramers(iter, Phi);
}

} // namespace zc_probe
} // namespace mrchem

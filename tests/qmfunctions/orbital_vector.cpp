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

#include <Eigen/Eigenvalues>

#include "mrchem.h"
#include "qmfunctions/Orbital.h"
#include "qmfunctions/orbital_utils.h"
#include "utils/math_utils.h"

using namespace mrchem;
using namespace orbital;

namespace orbital_vector_tests {

std::function<double(const mrcpp::Coord<3> &r)> f1 = [](const mrcpp::Coord<3> &r) -> double {
    double R = std::sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]);
    return std::exp(-1.0 * R * R);
};

std::function<double(const mrcpp::Coord<3> &r)> f2 = [](const mrcpp::Coord<3> &r) -> double {
    double R = std::sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]);
    return std::exp(-2.0 * R * R);
};

std::function<double(const mrcpp::Coord<3> &r)> f3 = [](const mrcpp::Coord<3> &r) -> double {
    double R = std::sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]);
    return std::exp(-3.0 * R * R);
};

std::function<double(const mrcpp::Coord<3> &r)> f4 = [](const mrcpp::Coord<3> &r) -> double {
    double R = std::sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]);
    return std::exp(-4.0 * R * R);
};

std::function<double(const mrcpp::Coord<3> &r)> f5 = [](const mrcpp::Coord<3> &r) -> double {
    double R = std::sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]);
    return std::exp(-5.0 * R * R);
};

std::function<double(const mrcpp::Coord<3> &r)> f6 = [](const mrcpp::Coord<3> &r) -> double {
    double R = std::sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]);
    return std::exp(-6.0 * R * R);
};

TEST_CASE("OrbitalVector", "[orbital_vector]") {
    const double prec = 1.0e-3;
    const double thrs = 1.0e-12;

    SECTION("push_back") {
        OrbitalVector Phi;
        Phi.push_back(Orbital(SPIN::Paired));
        Phi.push_back(Orbital(SPIN::Beta));
        Phi.push_back(Orbital(SPIN::Alpha));
        Phi.push_back(Orbital(SPIN::Beta));

        REQUIRE(Phi.size() == 4);
        REQUIRE(get_electron_number(Phi, SPIN::Paired) == 5);
        REQUIRE(get_electron_number(Phi, SPIN::Alpha) == 2);
        REQUIRE(get_electron_number(Phi, SPIN::Beta) == 3);
        REQUIRE(size_empty(Phi) == 0);
        REQUIRE(size_paired(Phi) == 1);
        REQUIRE(size_alpha(Phi) == 1);
        REQUIRE(size_beta(Phi) == 2);
        REQUIRE(get_multiplicity(Phi) == 2);

        Phi.clear();
        REQUIRE(Phi.size() == 0);
    }

    SECTION("adjoin/disjoin vectors") {
        OrbitalVector Phi;
        Phi.push_back(Orbital(SPIN::Paired));
        Phi.push_back(Orbital(SPIN::Alpha));
        Phi.push_back(Orbital(SPIN::Paired));
        Phi.push_back(Orbital(SPIN::Beta));
        Phi.push_back(Orbital(SPIN::Beta));

        OrbitalVector Phi_p = disjoin(Phi, SPIN::Paired);
        OrbitalVector Phi_a = disjoin(Phi, SPIN::Alpha);
        OrbitalVector Phi_b = disjoin(Phi, SPIN::Beta);

        REQUIRE(Phi.size() == 0);
        REQUIRE(Phi_p.size() == 2);
        REQUIRE(Phi_a.size() == 1);
        REQUIRE(Phi_b.size() == 2);

        Phi = adjoin(Phi, Phi_p);
        Phi = adjoin(Phi, Phi_a);
        Phi = adjoin(Phi, Phi_b);

        REQUIRE(Phi.size() == 5);
        REQUIRE(Phi_p.size() == 0);
        REQUIRE(Phi_a.size() == 0);
        REQUIRE(Phi_b.size() == 0);

        REQUIRE(Phi[0].spin() == SPIN::Paired);
        REQUIRE(Phi[1].spin() == SPIN::Paired);
        REQUIRE(Phi[2].spin() == SPIN::Alpha);
        REQUIRE(Phi[3].spin() == SPIN::Beta);
        REQUIRE(Phi[4].spin() == SPIN::Beta);
    }

    SECTION("copy vectors") {
        OrbitalVector Phi;
        Phi.push_back(Orbital(SPIN::Paired));
        Phi.push_back(Orbital(SPIN::Alpha));

        if (mrcpp::mpi::my_func(Phi[0])) mrcpp::project(Phi[0], f1, prec);
        if (mrcpp::mpi::my_func(Phi[1])) mrcpp::project(Phi[1], f2, prec);
        normalize(Phi);

        SECTION("copy constructor") {
            OrbitalVector Psi(Phi);
            REQUIRE(get_electron_number(Psi, SPIN::Paired) == get_electron_number(Phi, SPIN::Paired));
            REQUIRE(get_electron_number(Psi, SPIN::Alpha) == get_electron_number(Phi, SPIN::Alpha));
            REQUIRE(get_electron_number(Psi, SPIN::Beta) == get_electron_number(Phi, SPIN::Beta));

            DoubleVector norms = get_norms(Psi);
            REQUIRE(norms[0] == Catch::Approx(1.0));
            REQUIRE(norms[1] == Catch::Approx(1.0));
        }

        SECTION("default constructor plus assignment") {
            OrbitalVector Psi;
            Psi = Phi;
            REQUIRE(get_electron_number(Psi, SPIN::Paired) == get_electron_number(Phi, SPIN::Paired));
            REQUIRE(get_electron_number(Psi, SPIN::Alpha) == get_electron_number(Phi, SPIN::Alpha));
            REQUIRE(get_electron_number(Psi, SPIN::Beta) == get_electron_number(Phi, SPIN::Beta));

            DoubleVector norms = get_norms(Psi);
            REQUIRE(norms[0] == Catch::Approx(1.0));
            REQUIRE(norms[1] == Catch::Approx(1.0));
        }

        SECTION("default constructor plus deep copy") {
            OrbitalVector Psi;
            Psi = deep_copy(Phi);
            REQUIRE(get_electron_number(Psi, SPIN::Paired) == get_electron_number(Phi, SPIN::Paired));
            REQUIRE(get_electron_number(Psi, SPIN::Alpha) == get_electron_number(Phi, SPIN::Alpha));
            REQUIRE(get_electron_number(Psi, SPIN::Beta) == get_electron_number(Phi, SPIN::Beta));

            DoubleVector norms = get_norms(Psi);
            REQUIRE(norms[0] == Catch::Approx(1.0));
            REQUIRE(norms[1] == Catch::Approx(1.0));
        }

        SECTION("assigment constructor") {
            OrbitalVector Psi = Phi;
            REQUIRE(get_electron_number(Psi, SPIN::Paired) == get_electron_number(Phi, SPIN::Paired));
            REQUIRE(get_electron_number(Psi, SPIN::Alpha) == get_electron_number(Phi, SPIN::Alpha));
            REQUIRE(get_electron_number(Psi, SPIN::Beta) == get_electron_number(Phi, SPIN::Beta));

            DoubleVector norms = get_norms(Psi);
            REQUIRE(norms[0] == Catch::Approx(1.0));
            REQUIRE(norms[1] == Catch::Approx(1.0));
        }

        SECTION("parameter copy") {
            OrbitalVector Psi;
            Psi = param_copy(Phi);
            REQUIRE(get_electron_number(Psi, SPIN::Paired) == get_electron_number(Phi, SPIN::Paired));
            REQUIRE(get_electron_number(Psi, SPIN::Alpha) == get_electron_number(Phi, SPIN::Alpha));
            REQUIRE(get_electron_number(Psi, SPIN::Beta) == get_electron_number(Phi, SPIN::Beta));

            DoubleVector norms = get_norms(Psi);
            REQUIRE(norms[0] < thrs);
            REQUIRE(norms[1] < thrs);
        }
    }

    SECTION("normalization") {
        OrbitalVector Phi;
        Phi.push_back(Orbital(SPIN::Paired));
        Phi.push_back(Orbital(SPIN::Alpha));

        DoubleVector norms1 = get_norms(Phi);

        REQUIRE(norms1[0] == Catch::Approx(0.0));
        REQUIRE(norms1[1] == Catch::Approx(0.0));

        if (mrcpp::mpi::my_func(Phi[0])) mrcpp::project(Phi[0], f1, prec);
        if (mrcpp::mpi::my_func(Phi[1])) mrcpp::project(Phi[1], f2, prec);

        DoubleVector norms2 = get_norms(Phi);
        REQUIRE(norms2[0] > 0.0);
        REQUIRE(norms2[1] > 0.0);

        normalize(Phi);

        DoubleVector norms3 = get_norms(Phi);
        REQUIRE(norms3[0] == Catch::Approx(1.0));
        REQUIRE(norms3[1] == Catch::Approx(1.0));
    }

    SECTION("orthogonalization") {
        OrbitalVector Phi;
        Phi.push_back(Orbital(SPIN::Beta));
        Phi.push_back(Orbital(SPIN::Alpha));
        Phi.push_back(Orbital(SPIN::Alpha));
        Phi.push_back(Orbital(SPIN::Beta));
        Phi.distribute();

        if (true or mrcpp::mpi::my_func(Phi[0])) mrcpp::project(Phi[0], f1, prec);
        if (true or mrcpp::mpi::my_func(Phi[1])) mrcpp::project(Phi[1], f2, prec);
        if (true or mrcpp::mpi::my_func(Phi[2])) mrcpp::project(Phi[2], f3, prec);
        if (true or mrcpp::mpi::my_func(Phi[3])) mrcpp::project(Phi[3], f4, prec);

        // Complex phase rotation
        // NB: Phi becomes complex
        for (int n = 0; n < Phi.size(); n++) {
            double theta = (n + 1.0) * mrcpp::pi / 7.0;
            ComplexDouble phase(std::cos(theta), std::sin(theta));
            Phi[n].rescale(phase);
        }

        SECTION("Lowdin orthonormalize") {
            ComplexMatrix M = ComplexMatrix::Zero(Phi.size(), Phi.size());
            orthonormalize(-1.0, Phi, M);

            ComplexMatrix S = calc_overlap_matrix(Phi);
            for (int i = 0; i < S.rows(); i++) {
                for (int j = 0; j < S.cols(); j++) {
                    if (i == j) REQUIRE(std::abs(S(i, j)) == Catch::Approx(1.0));
                    if (i != j) REQUIRE(std::abs(S(i, j)) < thrs);
                }
            }
        }

        SECTION("diagonalize overlap") {
            auto S = calc_overlap_matrix(Phi);
            diagonalize(-1.0, Phi, S);
            for (int i = 0; i < S.rows(); i++) {
                for (int j = 0; j < S.cols(); j++) {
                    if (i == j) REQUIRE(std::abs(S(i, j)) == Catch::Approx(1.0));
                    if (i != j) REQUIRE(std::abs(S(i, j)) < thrs);
                }
            }
        }

        SECTION("diagonalize a 2-component Fock matrix") {
            OrbitalVector Chi;
            for (int spin : {SPIN::Alpha, SPIN::Alpha, SPIN::Beta, SPIN::Beta}) Chi.push_back(Orbital(spin));
            Chi.distribute();
            // linearly independent spinors with overlap between the alpha and the beta orbitals
            const std::function<double(const mrcpp::Coord<3> &r)> upper[4] = {f1, f2, f3, f4};
            const std::function<double(const mrcpp::Coord<3> &r)> lower[4] = {f2, f4, f1, f5};
            for (int i = 0; i < 4; i++) {
                if (not mrcpp::mpi::my_func(Chi[i])) continue;
                mrcpp::project(Chi[i], upper[i], prec);
                Chi[i].alloc_comp(1);
                mrcpp::project<3, double>(prec, *Chi[i].CompD[1], lower[i]);
                if (Chi[i].spin() == SPIN::Beta) Chi[i].func_ptr->data.c1[1] = -1.0; // as in the initial guesses
            }
            OrbitalVector Chi_0 = orbital::deep_copy(Chi);
            ComplexMatrix S_0 = calc_overlap_matrix(Chi_0);

            ComplexMatrix F_0(4, 4);
            for (int i = 0; i < 4; i++) {
                for (int j = 0; j < 4; j++) F_0(i, j) = ComplexDouble(1.0 / (1.0 + i + j), 0.1 * (i - j));
            }
            ComplexMatrix F = F_0;
            ComplexMatrix U = diagonalize(-1.0, Chi, F);

            // F must be the Fock matrix of the rotated orbitals, including its alpha-beta block
            ComplexMatrix F_ref = U.adjoint() * F_0 * U;
            REQUIRE(F_ref.block(0, 2, 2, 2).norm() > 1.0e-2);
            REQUIRE((F - F_ref).norm() < 1.0e-10 * F_ref.norm());

            // the orbitals must be rotated by the returned U
            ComplexMatrix S_0U = S_0 * U;
            REQUIRE((calc_overlap_matrix(Chi_0, Chi) - S_0U).norm() < 1.0e-10 * S_0U.norm());

            // orbital energies: eigenvalues of the full matrix, dealt out in pairs to alpha and beta
            Eigen::GeneralizedSelfAdjointEigenSolver<ComplexMatrix> es(F_0, S_0);
            DoubleVector eps = calc_eigenvalues(Chi, F);
            REQUIRE(eps(0) == Catch::Approx(es.eigenvalues()(0)));
            REQUIRE(eps(2) == Catch::Approx(es.eigenvalues()(1)));
            REQUIRE(eps(1) == Catch::Approx(es.eigenvalues()(2)));
            REQUIRE(eps(3) == Catch::Approx(es.eigenvalues()(3)));
            REQUIRE(eps.sum() == Catch::Approx(F.trace().real()));
        }

        SECTION("orbital energies of a Kramers-restricted set") {
            // mix three orbitals of known energy and their partners: W = [[A, -B*], [B, A*]] is unitary (Cayley transform of X)
            ComplexMatrix a(3, 3), b(3, 3);
            for (int i = 0; i < 3; i++) {
                for (int j = 0; j < 3; j++) {
                    a(i, j) = ComplexDouble(0.2 * (i - j), 0.3 / (1.0 + i + j));           // anti-Hermitian
                    b(i, j) = ComplexDouble(0.4 / (1.0 + i + j), 0.1 * (i + 1) * (j + 1)); // symmetric
                }
            }
            ComplexMatrix X(6, 6);
            X << a, -b.conjugate(), b, a.conjugate();
            ComplexMatrix Id = ComplexMatrix::Identity(6, 6);
            ComplexMatrix W = (Id - X).inverse() * (Id + X);
            DoubleVector energies(6);
            energies << -3.0, -2.0, -0.5, -3.0, -2.0, -0.5;
            ComplexMatrix F_full = W.adjoint() * energies.asDiagonal() * W;

            // orbitals that overlap with each other and with the partners: S_full = T^2 with a small change T - 1 of the same structure
            ComplexMatrix T = Id + 0.05 * (W + W.adjoint());
            F_full = (T * F_full * T).eval();
            ComplexMatrix S_full = T * T;

            // F = <phi_i|F|phi_j>, G = <K phi_i|F|phi_j>, S = <phi_i|phi_j>, B = <K phi_i|phi_j>
            ComplexMatrix F = F_full.topLeftCorner(3, 3), G = F_full.bottomLeftCorner(3, 3);
            ComplexMatrix S = S_full.topLeftCorner(3, 3), B = S_full.bottomLeftCorner(3, 3);
            REQUIRE(G.norm() > 1.0e-1);
            REQUIRE(B.norm() > 1.0e-2);
            DoubleVector eps = calc_kramers_eigenvalues(F, G, S, B);
            REQUIRE((eps - energies.head(3)).norm() < 1.0e-12);
        }
        SECTION("Gram-Schmidt orthonormalize") {
            orthogonalize(prec, Phi);
            normalize(Phi);

            ComplexMatrix S = calc_overlap_matrix(Phi);
            for (int i = 0; i < S.rows(); i++) {
                for (int j = 0; j < S.cols(); j++) {
                    if (i == j) REQUIRE(std::abs(S(i, j)) == Catch::Approx(1.0));
                    if (i != j) REQUIRE(std::abs(S(i, j)) < thrs);
                }
            }
        }

        SECTION("vector orthogonalize") {
            OrbitalVector Psi;
            Psi.push_back(Orbital(SPIN::Alpha));
            Psi.push_back(Orbital(SPIN::Beta));

            if (mrcpp::mpi::my_func(Psi[0])) mrcpp::project(Psi[0], f5, prec);
            if (mrcpp::mpi::my_func(Psi[1])) mrcpp::project(Psi[1], f6, prec);

            orthogonalize(prec, Phi);
            orthogonalize(prec, Psi, Phi);

            ComplexMatrix S = orbital::calc_overlap_matrix(Psi, Phi);
            for (int i = 0; i < S.rows(); i++) {
                for (int j = 0; j < S.cols(); j++) { REQUIRE(std::abs(S(i, j)) < thrs); }
            }
        }
    }

    SECTION("orbital transformations") {
        OrbitalVector Phi;
        Phi.push_back(Orbital(SPIN::Paired));
        Phi.push_back(Orbital(SPIN::Paired));

        if (mrcpp::mpi::my_func(Phi[0])) {
            mrcpp::project(Phi[0], f1, prec);
            mrcpp::project(Phi[1], f2, prec);
        }

        orthogonalize(prec, Phi);
        normalize(Phi);

        SECTION("unitary transformation") {
            double theta = 0.5;
            ComplexMatrix U(Phi.size(), Phi.size());
            U(0, 0) = std::cos(theta);
            U(0, 1) = -std::sin(theta);
            U(1, 0) = std::sin(theta);
            U(1, 1) = std::cos(theta);

            OrbitalVector Psi = rotate(Phi, U, prec);
            ComplexMatrix S = orbital::calc_overlap_matrix(Psi);
            for (int i = 0; i < S.rows(); i++) {
                for (int j = 0; j < S.cols(); j++) {
                    if (i == j) REQUIRE(std::abs(S(i, j)) == Catch::Approx(1.0));
                    if (i != j) REQUIRE(std::abs(S(i, j)) < thrs);
                }
            }
        }

        SECTION("vector addition") {
            // Complex phase rotation
            double theta = 0.6;
            ComplexDouble a(std::cos(theta), 0.0), b(0.0, std::sin(theta));
            OrbitalVector Psi = add(a, Phi, b, Phi, prec);

            ComplexMatrix S = orbital::calc_overlap_matrix(Psi);
            for (int i = 0; i < S.rows(); i++) {
                for (int j = 0; j < S.cols(); j++) {
                    if (i == j) REQUIRE(std::abs(S(i, j)) == Catch::Approx(1.0));
                    if (i != j) REQUIRE(std::abs(S(i, j)) < thrs);
                }
            }
        }
    }
}

} // namespace orbital_vector_tests

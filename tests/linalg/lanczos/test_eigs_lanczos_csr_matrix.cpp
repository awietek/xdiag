// SPDX-FileCopyrightText: 2025 Alexander Wietek <awietek@pks.mpg.de>
//
// SPDX-License-Identifier: Apache-2.0

#include <iostream>

#include <tests/blocks/electron/testcases_electron.hpp>
#include <tests/catch.hpp>

#include <xdiag/algebra/isapprox.hpp>
#include <xdiag/kernels/apply.hpp>
#include <xdiag/kernels/matrix.hpp>
#include <xdiag/kernels/sparse/csr_matrix.hpp>
#include <xdiag/linalg/lanczos/eigs_lanczos.hpp>
#include <xdiag/linalg/sparse_diag.hpp>
#include <xdiag/states/apply.hpp>
#include <xdiag/states/create_state.hpp>
#include <xdiag/states/dot.hpp>
#include <xdiag/states/norm.hpp>
#include <xdiag/utils/logger.hpp>

using namespace xdiag;

template <typename idx_t, typename coeff_t>
void test_eigs_lanczos_csr_matrix() {
  using namespace xdiag::testcases::electron;

  OpSum ops;

  int nsites = 6;
  int max_num_eigenvalue = 2;

  if (std::is_same<coeff_t, double>::value) {
    printf("  lanczos_eigenvector_real test ...\n");
    ops = freefermion_alltoall(nsites);
    ops["U"] = 5.0;

    for (int nup = 2; nup <= nsites / 2; ++nup)
      for (int ndn = 2; ndn <= nsites / 2; ++ndn) {

        // Compute exact evals
        auto block = Electron(nsites, nup, ndn);
        auto H = matrix(ops, block, block);
        arma::vec evals_mat;
        arma::eig_sym(evals_mat, H);

        // Compute evec with Lanczos
        auto spmat = csr_matrix<idx_t, coeff_t>(ops, block);
        auto res = eigs_lanczos(spmat, block, max_num_eigenvalue);
        auto evals = res.eigenvalues;
        auto [e0, _] = eig0(spmat, block);
        REQUIRE(isapprox(evals_mat(0), e0));

        // Compute energy of eigenvector
        for (int num_eigenvalue = 0; num_eigenvalue < max_num_eigenvalue;
             ++num_eigenvalue) {
          auto v = res.eigenvectors.col(num_eigenvalue);
          // XDIAG_SHOW(norm(v));
          REQUIRE(isapprox(norm(v), 1.0));

          auto Hv = v;
          apply(ops, v, Hv);
          double e = dot(v, Hv);

          // XDIAG_SHOW(num_eigenvalue);
          // XDIAG_SHOW(e);
          // XDIAG_SHOW(evals_mat(num_eigenvalue));
          REQUIRE(isapprox(real(e), evals_mat(num_eigenvalue)));
          REQUIRE(isapprox(imag(e), 0.0));
        }
      }
  }

  if (std::is_same<coeff_t, complex>::value) {

    printf("  lanczos_eigenvector_cplx test ...\n");
    ops = freefermion_alltoall_complex_updn(nsites);
    for (int nup = 2; nup <= nsites / 3; ++nup)
      for (int ndn = 2; ndn <= nsites / 3; ++ndn) {

        // Create block and matrix for comparison
        auto block = Electron(nsites, nup, ndn);
        auto H = matrixC(ops, block, block);
        arma::vec evals_mat;
        arma::eig_sym(evals_mat, H);

        // Compute evec with Lanczos

        auto spmat = csr_matrix<idx_t, coeff_t>(ops, block);
        auto res =
            eigs_lanczos(spmat, block, max_num_eigenvalue, 1e-12, 1000, true);
        auto [e0, _] = eig0(spmat, block);
        REQUIRE(isapprox(evals_mat(0), e0));

        // Compute energy of eigenvector
        for (int num_eigenvalue = 0; num_eigenvalue < max_num_eigenvalue;
             ++num_eigenvalue) {
          auto v = res.eigenvectors.col(num_eigenvalue);
          REQUIRE(isapprox(norm(v), 1.0));
          auto Hv = v;
          apply(ops, v, Hv);
          auto e = dotC(v, Hv);
          REQUIRE(isapprox(real(e), evals_mat(num_eigenvalue)));
          REQUIRE(isapprox(imag(e), 0.0));
        }
      }
  }
}

TEST_CASE("eigs_lanczos_csr_matrix", "[lanczos]") try {
  Log("eigs_lanczos_csr_matrix int32_t double");
  test_eigs_lanczos_csr_matrix<int32_t, double>();
  Log("eigs_lanczos_csr_matrix int32_t complex");
  test_eigs_lanczos_csr_matrix<int32_t, complex>();
  Log("eigs_lanczos_csr_matrix int64_t double");
  test_eigs_lanczos_csr_matrix<int64_t, double>();
  Log("eigs_lanczos_csr_matrix int64_t complex");
  test_eigs_lanczos_csr_matrix<int64_t, complex>();
} catch (xdiag::Error e) {
  xdiag::error_trace(e);
  throw;
}

template <typename idx_t, typename coeff_t>
static void test_eigs_lanczos_csr_matrix_edge_cases() {
  using namespace xdiag::testcases::electron;

  // 1. Deflation with r.niterations < neigvals <= dim(block)
  if constexpr (std::is_same_v<coeff_t, double>) {
    auto block = Spinhalf(6); // dim == 64
    OpSum ops;
    ops += Op("SdotS", {0, 1});
    auto spmat = csr_matrix<idx_t, coeff_t>(ops, block);

    auto res = eigs_lanczos(spmat, block, 5);
    REQUIRE(res.criterion == "deflated");
    REQUIRE(res.niterations == 2);
    REQUIRE(res.eigenvalues.size() == 2);
    REQUIRE(res.eigenvectors.ncols() == 2);
    REQUIRE(isreal(res.eigenvectors));
    REQUIRE(isapprox(res.eigenvalues(0), -0.75));
    REQUIRE(isapprox(res.eigenvalues(1), 0.25));
    for (int64_t i = 0; i < 2; ++i) {
      State v = res.eigenvectors.col(i);
      REQUIRE(isapprox(norm(v), 1.0));
      State Hv = v;
      apply(ops, v, Hv);
      REQUIRE(arma::norm(Hv.vector(0, false) -
                         res.eigenvalues(i) * v.vector(0, false)) < 1e-10);
    }
  } else {
    auto block = Spinhalf(4); // dim == 16
    OpSum ops;
    ops += complex(0.0, 1.0) * Op("S+", 0) * Op("S-", 1);
    ops += complex(0.0, -1.0) * Op("S-", 0) * Op("S+", 1);
    auto spmat = csr_matrix<idx_t, coeff_t>(ops, block);

    auto res = eigs_lanczos(spmat, block, 5);
    REQUIRE(res.criterion == "deflated");
    REQUIRE(res.niterations == 3);
    REQUIRE(res.eigenvalues.size() == 3);
    REQUIRE(res.eigenvectors.ncols() == 3);
    REQUIRE(!isreal(res.eigenvectors));
    REQUIRE(isapprox(res.eigenvalues(0), -1.0));
    REQUIRE(isapprox(res.eigenvalues(1), 0.0));
    REQUIRE(isapprox(res.eigenvalues(2), 1.0));
    for (int64_t i = 0; i < 3; ++i) {
      State v = res.eigenvectors.col(i);
      REQUIRE(isapprox(norm(v), 1.0));
      State Hv = v;
      apply(ops, v, Hv);
      complex rq = dotC(v, Hv);
      REQUIRE(isapprox(real(rq), res.eigenvalues(i)));
      REQUIRE(isapprox(imag(rq), 0.0));
      REQUIRE(arma::norm(Hv.vectorC(0, false) -
                         res.eigenvalues(i) * v.vectorC(0, false)) < 1e-10);
    }
  }

  // 2. max_iterations < neigvals & zero-norm initial state
  {
    auto block = Spinhalf(6, 3); // dim == 20
    OpSum ops;
    for (int i = 0; i < 6; ++i) {
      ops += Op("SdotS", {i, (i + 1) % 6});
    }
    if constexpr (!std::is_same_v<coeff_t, double>) {
      ops += complex(0.0, 0.5) * Op("S+", 0) * Op("S-", 1);
      ops += complex(0.0, -0.5) * Op("S-", 0) * Op("S+", 1);
    }
    auto spmat = csr_matrix<idx_t, coeff_t>(ops, block);

    auto res = eigs_lanczos(spmat, block, 5, 1e-12, 2);
    REQUIRE(res.criterion == "maxiterations");
    REQUIRE(res.niterations == 2);
    REQUIRE(res.eigenvalues.size() == 2);
    REQUIRE(res.eigenvectors.ncols() == 2);
    for (int64_t i = 0; i < 2; ++i) {
      State vi = res.eigenvectors.col(i);
      REQUIRE(isapprox(norm(vi), 1.0));
      State Hvi = vi;
      apply(ops, vi, Hvi);
      if constexpr (std::is_same_v<coeff_t, double>) {
        REQUIRE(isapprox(dot(vi, Hvi), res.eigenvalues(i)));
      } else {
        complex rq = dotC(vi, Hvi);
        REQUIRE(isapprox(real(rq), res.eigenvalues(i)));
        REQUIRE(isapprox(imag(rq), 0.0));
      }
    }
    if constexpr (std::is_same_v<coeff_t, double>) {
      REQUIRE(std::abs(dot(res.eigenvectors.col(0), res.eigenvectors.col(1))) <
              1e-10);
    } else {
      REQUIRE(std::abs(dotC(res.eigenvectors.col(0), res.eigenvectors.col(1))) <
              1e-10);
    }

    State zs = zero_state(block, true);
    auto res_zero = eigs_lanczos(spmat, zs, 3);
    REQUIRE(res_zero.niterations == 0);
    REQUIRE(res_zero.eigenvalues.size() == 0);
    REQUIRE(!isvalid(res_zero.eigenvectors));
  }

  // 3. Mixed real/complex CSRMatrix and starting State
  {
    auto block = Electron(4, 2, 2);
    OpSum ops = std::is_same_v<coeff_t, double>
                    ? freefermion_alltoall(4)
                    : freefermion_alltoall_complex_updn(4);
    if constexpr (std::is_same_v<coeff_t, double>) {
      ops["U"] = 5.0;
    }
    auto spmat = csr_matrix<idx_t, coeff_t>(ops, block);
    arma::vec evals_exact;
    if constexpr (std::is_same_v<coeff_t, double>) {
      arma::eig_sym(evals_exact, matrix(ops, block, block));
    } else {
      arma::eig_sym(evals_exact, matrixC(ops, block, block));
    }

    // Opposite realness for state0: complex state for real CSRMatrix,
    // real state for complex CSRMatrix.
    bool state_real = !std::is_same_v<coeff_t, double>;
    State psi0 = random_state(block, state_real, 1, 42);
    State psi0_orig = psi0;

    auto res = eigs_lanczos(spmat, psi0, 2);
    REQUIRE(!isreal(res.eigenvectors));
    REQUIRE(isreal(psi0) == state_real);
    REQUIRE(res.eigenvectors.ncols() == 2);
    for (int64_t i = 0; i < 2; ++i) {
      REQUIRE(isapprox(res.eigenvalues(i), evals_exact(i)));
      State v = res.eigenvectors.col(i);
      REQUIRE(isapprox(norm(v), 1.0));
      State Hv = v;
      apply(ops, v, Hv);
      complex rq = dotC(v, Hv);
      REQUIRE(isapprox(real(rq), res.eigenvalues(i)));
      REQUIRE(isapprox(imag(rq), 0.0));
      REQUIRE(arma::norm(Hv.vectorC(0, false) -
                         res.eigenvalues(i) * v.vectorC(0, false)) < 1e-5);
    }
    REQUIRE(isapprox(psi0, psi0_orig));
  }
}

TEST_CASE("eigs_lanczos_csr_matrix_edge_cases", "[lanczos]") try {
  test_eigs_lanczos_csr_matrix_edge_cases<int32_t, double>();
  test_eigs_lanczos_csr_matrix_edge_cases<int32_t, complex>();
  test_eigs_lanczos_csr_matrix_edge_cases<int64_t, double>();
  test_eigs_lanczos_csr_matrix_edge_cases<int64_t, complex>();
} catch (xdiag::Error e) {
  xdiag::error_trace(e);
  throw;
}

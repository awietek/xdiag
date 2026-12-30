// SPDX-FileCopyrightText: 2025 Alexander Wietek <awietek@pks.mpg.de>
//
// SPDX-License-Identifier: Apache-2.0

#include <iostream>

#include <tests/blocks/electron/testcases_electron.hpp>
#include <tests/catch.hpp>

#include <xdiag/algebra/isapprox.hpp>
#include <xdiag/kernels/apply.hpp>
#include <xdiag/kernels/matrix.hpp>
#include <xdiag/linalg/lanczos/eigs_lanczos.hpp>
#include <xdiag/linalg/sparse_diag.hpp>
#include <xdiag/states/apply.hpp>
#include <xdiag/states/create_state.hpp>
#include <xdiag/states/dot.hpp>
#include <xdiag/states/norm.hpp>
#include <xdiag/utils/logger.hpp>

using namespace xdiag;

TEST_CASE("eigs_lanczos", "[lanczos]") {
  using namespace xdiag::testcases::electron;

  OpSum ops;

  int nsites = 6;
  int max_num_eigenvalue = 2;

  Log("lanczos_eigenvector_real test ...");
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
      auto res = eigs_lanczos(ops, block, max_num_eigenvalue);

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
  Log("Done.");

  Log("lanczos_eigenvector_cplx test ...");
  ops = freefermion_alltoall_complex_updn(nsites);

  for (int nup = 2; nup <= nsites / 3; ++nup)
    for (int ndn = 2; ndn <= nsites / 3; ++ndn) {

      // Create block and matrix for comparison
      auto block = Electron(nsites, nup, ndn);
      auto H = matrixC(ops, block, block);
      arma::vec evals_mat;
      arma::eig_sym(evals_mat, H);

      // Compute evec with Lanczos
      try {
        auto res =
            eigs_lanczos(ops, block, max_num_eigenvalue, 1e-12, 1000, true);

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
      } catch (Error e) {
        error_trace(e);
        throw;
      }
    }
  Log("Done.");
}

namespace {

void require_orthonormal_ritz(OpSum const &ops, EigsLanczosResult const &res,
                              bool check_residual, double tol = 1e-10,
                              double resid_tol = 1e-10) {
  int64_t ncols = res.eigenvectors.ncols();
  REQUIRE(ncols >= 1);
  REQUIRE(res.eigenvalues.size() >= static_cast<arma::uword>(ncols));

  for (int64_t i = 0; i < ncols; ++i) {
    State vi = res.eigenvectors.col(i);
    REQUIRE(isapprox(norm(vi), 1.0, tol, tol));

    State Hvi = vi;
    apply(ops, vi, Hvi);

    double e = res.eigenvalues(i);
    if (isreal(vi)) {
      REQUIRE(std::abs(dot(vi, Hvi) - e) < tol);
      if (check_residual) {
        double resid = arma::norm(Hvi.vector(0, false) - e * vi.vector(0, false));
        REQUIRE(resid < resid_tol);
      }
      for (int64_t j = 0; j < i; ++j) {
        State vj = res.eigenvectors.col(j);
        REQUIRE(std::abs(dot(vi, vj)) < tol);
      }
    } else {
      complex rq = dotC(vi, Hvi);
      REQUIRE(std::abs(real(rq) - e) < tol);
      REQUIRE(std::abs(imag(rq)) < tol);
      if (check_residual) {
        double resid =
            arma::norm(Hvi.vectorC(0, false) - e * vi.vectorC(0, false));
        REQUIRE(resid < resid_tol);
      }
      for (int64_t j = 0; j < i; ++j) {
        State vj = res.eigenvectors.col(j);
        REQUIRE(std::abs(dotC(vi, vj)) < tol);
      }
    }
  }
}

} // namespace

TEST_CASE("eigs_lanczos_deflation_and_max_iterations", "[lanczos]") {
  // 1. neigvals > dim(block) (issue #32 original reproducer)
  {
    auto block = Electron(6, 0, 0); // dim == 1
    OpSum ops;
    for (int i = 0; i < 5; ++i) {
      ops += "t" * Op("Hop", {i, i + 1});
    }
    ops += "U" * Op("HubbardU");
    ops["t"] = -1.0;
    ops["U"] = -6.0;

    auto res = eigs_lanczos(ops, block, 3);
    REQUIRE(res.niterations == 1);
    REQUIRE(res.eigenvalues.size() == 1);
    REQUIRE(res.eigenvectors.ncols() == 1);
    REQUIRE(isapprox(res.eigenvalues(0), 0.0));
    require_orthonormal_ritz(ops, res, true);
  }
  {
    auto block = Spinhalf(2, 1); // dim == 2
    OpSum ops;
    ops += Op("SdotS", {0, 1});
    auto H = matrix(ops, block, block);
    arma::vec evals_exact;
    arma::eig_sym(evals_exact, H);

    auto res = eigs_lanczos(ops, block, 5);
    REQUIRE(res.niterations == 2);
    REQUIRE(res.eigenvalues.size() == 2);
    REQUIRE(res.eigenvectors.ncols() == 2);
    for (int64_t i = 0; i < 2; ++i) {
      REQUIRE(isapprox(res.eigenvalues(i), evals_exact(i)));
    }
    require_orthonormal_ritz(ops, res, true);
  }

  // 2. Exact eigenstate -> 1-step deflation with neigvals <= dim(block)
  {
    auto block = Spinhalf(6); // dim == 64
    OpSum ops;
    for (int i = 0; i < 6; ++i) {
      ops += Op("SdotS", {i, (i + 1) % 6});
    }
    State psi0 = product_state(block, {1, 1, 1, 1, 1, 1});
    State psi0_orig = psi0;

    auto res = eigs_lanczos(ops, psi0, 4);
    REQUIRE(res.criterion == "deflated");
    REQUIRE(res.niterations == 1);
    REQUIRE(res.eigenvalues.size() == 1);
    REQUIRE(res.eigenvectors.ncols() == 1);
    REQUIRE(isreal(res.eigenvectors));
    REQUIRE(isapprox(res.eigenvalues(0), 1.5));
    require_orthonormal_ritz(ops, res, true);
    REQUIRE(isapprox(psi0, psi0_orig));
  }

  // 3. Random initial state -> 2-step deflation in large Hilbert space
  {
    auto block = Spinhalf(6); // dim == 64
    OpSum ops;
    ops += Op("SdotS", {0, 1}); // eigenvalues {-0.75, +0.25} only

    auto res = eigs_lanczos(ops, block, 5);
    REQUIRE(res.criterion == "deflated");
    REQUIRE(res.niterations == 2);
    REQUIRE(res.eigenvalues.size() == 2);
    REQUIRE(res.eigenvectors.ncols() == 2);
    REQUIRE(isreal(res.eigenvectors));
    REQUIRE(isapprox(res.eigenvalues(0), -0.75));
    REQUIRE(isapprox(res.eigenvalues(1), 0.25));
    require_orthonormal_ritz(ops, res, true);
  }

  // 4. Complex Hamiltonian -> 3-step deflation in large Hilbert space
  {
    auto block = Spinhalf(4); // dim == 16
    OpSum ops;
    ops += complex(0.0, 1.0) * Op("S+", 0) * Op("S-", 1);
    ops += complex(0.0, -1.0) * Op("S-", 0) * Op("S+", 1);

    auto res = eigs_lanczos(ops, block, 5);
    REQUIRE(res.criterion == "deflated");
    REQUIRE(res.niterations == 3);
    REQUIRE(res.eigenvalues.size() == 3);
    REQUIRE(res.eigenvectors.ncols() == 3);
    REQUIRE(!isreal(res.eigenvectors));
    REQUIRE(isapprox(res.eigenvalues(0), -1.0));
    REQUIRE(isapprox(res.eigenvalues(1), 0.0));
    REQUIRE(isapprox(res.eigenvalues(2), 1.0));
    require_orthonormal_ritz(ops, res, true);
  }

  // 5. max_iterations < neigvals
  {
    auto block = Spinhalf(6, 3); // dim == 20
    OpSum ops;
    for (int i = 0; i < 6; ++i) {
      ops += Op("SdotS", {i, (i + 1) % 6});
    }

    auto res = eigs_lanczos(ops, block, 6, 1e-12, 3);
    REQUIRE(res.criterion == "maxiterations");
    REQUIRE(res.niterations == 3);
    REQUIRE(res.eigenvalues.size() == 3);
    REQUIRE(res.eigenvectors.ncols() == 3);
    require_orthonormal_ritz(ops, res, false);
  }

  // 6. Zero-norm initial state (real and complex)
  {
    auto block = Spinhalf(4);
    OpSum ops_real;
    ops_real += Op("SdotS", {0, 1});
    OpSum ops_cplx;
    ops_cplx += complex(0.0, 1.0) * Op("S+", 0) * Op("S-", 1);
    ops_cplx += complex(0.0, -1.0) * Op("S-", 0) * Op("S+", 1);

    State zs_real = zero_state(block, true);
    State zs_cplx = zero_state(block, false);

    for (auto const &res : {eigs_lanczos(ops_real, zs_real, 3),
                            eigs_lanczos(ops_real, zs_cplx, 3),
                            eigs_lanczos(ops_cplx, zs_real, 3)}) {
      REQUIRE(res.niterations == 0);
      REQUIRE(res.eigenvalues.size() == 0);
      REQUIRE(!isvalid(res.eigenvectors));
    }
  }
}

TEST_CASE("eigs_lanczos_mixed_real_complex", "[lanczos]") {
  using namespace xdiag::testcases::electron;

  // 1. Real ops + real block + complex starting state
  {
    auto block = Electron(4, 2, 2);
    OpSum ops = freefermion_alltoall(4);
    ops["U"] = 5.0;
    auto H = matrix(ops, block, block);
    arma::vec evals_exact;
    arma::eig_sym(evals_exact, H);

    State psi0 = random_state(block, false, 1, 42);
    State psi0_orig = psi0;

    auto res = eigs_lanczos(ops, psi0, 2);
    REQUIRE(!isreal(res.eigenvectors));
    REQUIRE(res.eigenvectors.ncols() == 2);
    for (int64_t i = 0; i < 2; ++i) {
      REQUIRE(isapprox(res.eigenvalues(i), evals_exact(i)));
    }
    require_orthonormal_ritz(ops, res, true, 1e-10, 1e-5);
    REQUIRE(isapprox(psi0, psi0_orig));
  }

  // 2. Complex ops + real block + real starting state
  {
    auto block = Electron(4, 2, 2);
    OpSum ops = freefermion_alltoall_complex_updn(4);
    auto H = matrixC(ops, block, block);
    arma::vec evals_exact;
    arma::eig_sym(evals_exact, H);

    State psi0 = random_state(block, true, 1, 42);
    State psi0_orig = psi0;

    auto res = eigs_lanczos(ops, psi0, 3);
    REQUIRE(!isreal(res.eigenvectors));
    REQUIRE(isreal(psi0));
    REQUIRE(res.eigenvectors.ncols() == 3);
    for (int64_t i = 0; i < 3; ++i) {
      REQUIRE(isapprox(res.eigenvalues(i), evals_exact(i)));
    }
    require_orthonormal_ritz(ops, res, true, 1e-10, 1e-5);
    REQUIRE(isapprox(psi0, psi0_orig));
  }

  // 3. Real ops + complex symmetry block (k = 1) + unnormalized state & .real()
  {
    auto irreps = get_cyclic_group_irreps(6);
    auto block = Spinhalf(6, 3, irreps[1]); // complex irrep
    REQUIRE(!isreal(block));
    OpSum ops;
    for (int i = 0; i < 6; ++i) {
      ops += Op("SdotS", {i, (i + 1) % 6});
    }
    auto H = matrixC(ops, block, block);
    arma::vec evals_exact;
    arma::eig_sym(evals_exact, H);

    State psi0 = random_state(block, false, 1, 42) * 3.5;
    State psi0_orig = psi0;

    auto res = eigs_lanczos(ops, psi0, 2);
    REQUIRE(!isreal(res.eigenvectors));
    REQUIRE(res.eigenvectors.ncols() == 2);
    for (int64_t i = 0; i < 2; ++i) {
      REQUIRE(isapprox(res.eigenvalues(i), evals_exact(i)));
    }
    require_orthonormal_ritz(ops, res, true, 1e-10, 1e-5);
    REQUIRE(isapprox(psi0, psi0_orig));

    // Real-typed State view on a complex block (from State::real())
    State psi0_real = psi0.real();
    REQUIRE(isreal(psi0_real));
    auto res_real_init = eigs_lanczos(ops, psi0_real, 2);
    REQUIRE(!isreal(res_real_init.eigenvectors));
    REQUIRE(isreal(psi0_real));
    REQUIRE(res_real_init.eigenvectors.ncols() == 2);
    for (int64_t i = 0; i < 2; ++i) {
      REQUIRE(isapprox(res_real_init.eigenvalues(i), evals_exact(i)));
    }
    require_orthonormal_ritz(ops, res_real_init, true, 1e-10, 1e-5);
  }
}

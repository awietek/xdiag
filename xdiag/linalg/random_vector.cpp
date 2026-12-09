// SPDX-FileCopyrightText: 2026 Alexander Wietek <awietek@pks.mpg.de>
//
// SPDX-License-Identifier: Apache-2.0

#include "random_vector.hpp"

#include <random>
#include <xdiag/core/math/complex.hpp>
#include <xdiag/core/random/hash_functions.hpp>
#include <xdiag/core/random/random.hpp>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace xdiag::linalg {

template <typename coeff_t>
void fill_random_normal_vector(arma::Col<coeff_t> &v, int64_t seed) {

#ifdef _OPENMP
#pragma omp parallel
  {
    int64_t size = v.size();
    int64_t thread_num = omp_get_thread_num();
    int64_t num_threads = omp_get_num_threads();
    int64_t chunksize = size / num_threads;
    int64_t start = thread_num * chunksize;
    int64_t end =
        (thread_num == num_threads - 1) ? size : (thread_num + 1) * chunksize;

    int64_t discard = core::random_normal_discard();

    if constexpr (isreal<coeff_t>()) {
      std::mt19937 gen(seed);
      gen.discard(discard * start);

      for (int64_t idx = start; idx < end; ++idx) {
        v(idx) = core::random_normal(gen);
      }

    } else {
      std::mt19937 genr(seed);
      std::mt19937 geni(core::hash_fnv1((uint32_t)seed));
      genr.discard(discard * start);
      geni.discard(discard * start);

      for (int64_t idx = start; idx < end; ++idx) {
        auto r = core::random_normal(genr);
        auto i = core::random_normal(geni);
        v(idx) = {r, i};
      }
    }
  }
#else
  std::mt19937 gen(seed);
  for (arma::uword idx = 0; idx < v.size(); ++idx) {
    v(idx) = core::random_normal(gen);
  }
#endif
}

template void fill_random_normal_vector<double>(arma::Col<double> &v,
                                                int64_t seed);
template void fill_random_normal_vector<complex>(arma::Col<complex> &v,
                                                 int64_t seed);

} // namespace xdiag::linalg

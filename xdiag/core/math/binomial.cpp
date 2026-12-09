// SPDX-FileCopyrightText: 2025 Alexander Wietek <awietek@pks.mpg.de>
//
// SPDX-License-Identifier: Apache-2.0

#include "binomial.hpp"

#include <array>

namespace xdiag::core {

// Binomial coefficient C(n, k), computed directly; 0 if k < 0 or k > n.
static constexpr int64_t binom(int64_t n, int64_t k) {
  if (k > n || k < 0) {
    return 0;
  }
  // Use symmetry to avoid overflow: C(n,k) = C(n,n-k)
  if (k > n - k) {
    k = n - k;
  }
  int64_t res = 1;
  for (int64_t i = 1; i <= k; i++) {
    int64_t m = n - i + 1;
    res = (res / i) * m + ((res % i) * m) / i;
  }
  return res;
}

// Create a table for 32 x 32 binomial coefficients
static constexpr int64_t max_d = 5;
static constexpr int64_t max_nk = (1 << max_d);
static constexpr int64_t max_nk2 = max_nk * max_nk;

static constexpr std::array<int64_t, max_nk2> get_binomial_table() {
  std::array<int64_t, max_nk2> table{0};
  for (int64_t n = 0; n < max_nk; ++n) {
    for (int64_t k = 0; k < max_nk; ++k) {
      table[(n << max_d) | k] = binom(n, k);
    }
  }
  return table;
}

static constexpr std::array<int64_t, max_nk2> binomial_table =
    get_binomial_table();

int64_t binomial(int64_t n, int64_t k) {

  // compute binomial if n or k >= 32
  if ((n >> max_d) || (k >> max_d)) {
    return binom(n, k);
  } else { // otherwise look it up
    return binomial_table[(n << max_d) | k];
  }
}

} // namespace xdiag::core

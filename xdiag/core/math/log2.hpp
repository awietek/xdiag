// SPDX-FileCopyrightText: 2025 Alexander Wietek <awietek@pks.mpg.de>
//
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include <cstdint>
#include <type_traits>

namespace xdiag::core {

// floor(log2(x)) for x >= 1; returns 0 for x <= 1.
template <typename T> constexpr int64_t floorlog2(T x) noexcept {
  static_assert(std::is_integral<T>::value, "floorlog2 requires an integer");
  int64_t result = 0;
  while (x > 1) {
    x >>= 1;
    ++result;
  }
  return result;
}

// ceil(log2(x)) for x >= 1; returns 0 for x <= 1.
template <typename T> constexpr int64_t ceillog2(T x) noexcept {
  return x <= 1 ? 0 : floorlog2(x - 1) + 1;
}

} // namespace xdiag::core

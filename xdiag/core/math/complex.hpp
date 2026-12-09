// SPDX-FileCopyrightText: 2026 Alexander Wietek <awietek@pks.mpg.de>
//
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include <complex>
#include <type_traits>

namespace xdiag {

using complex = std::complex<double>;

template <typename T> constexpr bool isreal() noexcept {
  return std::is_floating_point<std::decay_t<T>>::value;
}

// Uniform real/imag/conj overloads for both double and complex.
// For double: imag returns 0, conj is identity.
constexpr double real(double x) noexcept { return x; }
constexpr double real(complex x) noexcept { return x.real(); }

constexpr double imag(double) noexcept { return 0.; }
constexpr double imag(complex x) noexcept { return x.imag(); }

constexpr double conj(double x) noexcept { return x; }
// written out by hand since std::conj is not constexpr before C++20
constexpr complex conj(complex x) noexcept {
  return complex(x.real(), -x.imag());
}

} // namespace xdiag

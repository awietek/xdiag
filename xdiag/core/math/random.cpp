// SPDX-FileCopyrightText: 2026 Alexander Wietek <awietek@pks.mpg.de>
//
// SPDX-License-Identifier: Apache-2.0

#include "random.hpp"

#include <cmath>
#include <xdiag/core/math/numbers.hpp>
#include <xdiag/core/log/error.hpp>

namespace xdiag::core {

double random_uniform_real(std::mt19937 &gen, double a, double b) {
  return std::uniform_real_distribution<double>(a, b)(gen);
}

double boxmuller_single(std::mt19937 &gen) {
  constexpr double twopi = 2.0 * core::pi;

  double u1 = 1.0 - random_uniform_real(gen); // [0, 1) -> (0, 1]
  double u2 = random_uniform_real(gen);
  double radius = std::sqrt(-2 * std::log(u1));
  double theta = twopi * u2;
  return radius * std::cos(theta);
  // return radius * std::sin(theta);
}

// Comment: std::normal_distribution is not deterministic with discard
// so xdiag uses own boxmuller algorithm to create random normal numbers
double random_normal(std::mt19937 &gen, double mean, double std) {
  double z = boxmuller_single(gen);
  return mean + std * z;
}

template <class distro_f> static int64_t random_discard(distro_f distro) try {
  std::mt19937 gen(42);
  double r1 = distro(gen);
  double r2 = distro(gen);
  (void)r1;

  for (int64_t i = 0; i < 10; ++i) {
    std::mt19937 gen2(42);
    gen2.discard(i);
    double r = distro(gen2);
    if (std::abs(r - r2) < 1e-12) {
      return i;
    }
  }
  XDIAG_THROW("Error initializing RNG: could not determine random_discard");
}
XDIAG_CATCH

int64_t random_uniform_real_discard() {
  return random_discard(
      [](std::mt19937 &gen) { return random_uniform_real(gen); });
}

int64_t random_normal_discard() {
  return random_discard([](std::mt19937 &gen) { return random_normal(gen); });
}

} // namespace xdiag::core

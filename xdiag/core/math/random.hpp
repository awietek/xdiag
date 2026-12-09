// SPDX-FileCopyrightText: 2025 Alexander Wietek <awietek@pks.mpg.de>
//
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include <cstdint>
#include <random>

namespace xdiag::core {

double random_uniform_real(std::mt19937 &gen, double a = 0.0, double b = 1.0);

double boxmuller_single(std::mt19937 &gen);

// Comment: std::normal_distribution is not deterministic with discard
// so xdiag uses own boxmuller algorithm to create random normal numbers
double random_normal(std::mt19937 &gen, double mean = 0.0, double std = 1.0);

int64_t random_uniform_real_discard();
int64_t random_normal_discard();

} // namespace xdiag::core

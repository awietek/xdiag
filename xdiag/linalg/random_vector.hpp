// SPDX-FileCopyrightText: 2026 Alexander Wietek <awietek@pks.mpg.de>
//
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include <cstdint>
#include <xdiag/linalg/armadillo.hpp>

namespace xdiag::linalg {

template <typename coeff_t>
void fill_random_normal_vector(arma::Col<coeff_t> &v, int64_t seed);

}

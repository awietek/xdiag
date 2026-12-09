// SPDX-FileCopyrightText: 2025 Alexander Wietek <awietek@pks.mpg.de>
//
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include <cstdint>

namespace xdiag {

// common error checks
void check_dimension_reasonable(int64_t dim);
void check_dimension_works_with_blas_int_size(int64_t dim);
template <typename bit_t> void check_nsites_work_with_bits(int64_t nsites);

} // namespace xdiag

// SPDX-FileCopyrightText: 2025 Alexander Wietek <awietek@pks.mpg.de>
//
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include <cstdint>

namespace xdiag::core {

// Binomial coefficient C(n, k), table lookup for n, k < 32, computed directly
// otherwise
int64_t binomial(int64_t n, int64_t k);

} // namespace xdiag::core

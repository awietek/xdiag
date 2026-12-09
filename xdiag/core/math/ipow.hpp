// SPDX-FileCopyrightText: 2025 Alexander Wietek <awietek@pks.mpg.de>
//
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include <cstdint>

namespace xdiag::core {

// Integer power base^exp; returns 1 if exp <= 0.
int64_t ipow(int64_t base, int64_t exp);

} // namespace xdiag::core

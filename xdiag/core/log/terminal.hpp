// SPDX-FileCopyrightText: 2026 Alexander Wietek <awietek@pks.mpg.de>
//
// SPDX-License-Identifier: Apache-2.0

#pragma once

namespace xdiag::core {

// true if standard output / standard error is attached to a terminal, false if
// it is redirected to a file or a pipe (or if this cannot be determined)
bool stdout_is_terminal();
bool stderr_is_terminal();

} // namespace xdiag::core

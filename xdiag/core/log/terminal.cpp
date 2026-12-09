// SPDX-FileCopyrightText: 2026 Alexander Wietek <awietek@pks.mpg.de>
//
// SPDX-License-Identifier: Apache-2.0

#include "terminal.hpp"

#include <cstdio>

#if defined(_WIN32)
#include <io.h>
#elif defined(__unix__) || defined(__APPLE__)
#include <unistd.h>
#endif

namespace xdiag::core {

static bool is_terminal(std::FILE *stream) {
#if defined(_WIN32)
  return _isatty(_fileno(stream)) != 0;
#elif defined(__unix__) || defined(__APPLE__)
  return isatty(fileno(stream)) != 0;
#else
  (void)stream;
  return false;
#endif
}

bool stdout_is_terminal() { return is_terminal(stdout); }
bool stderr_is_terminal() { return is_terminal(stderr); }

} // namespace xdiag::core

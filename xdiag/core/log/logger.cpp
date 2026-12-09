// SPDX-FileCopyrightText: 2025 Alexander Wietek <awietek@pks.mpg.de>
//
// SPDX-License-Identifier: Apache-2.0

#include "logger.hpp"

#include <iostream>
#include <string>

#include <xdiag/core/log/terminal.hpp>

namespace xdiag::core {

void Logger::print(std::string_view formatstr,
                   std::vector<FormatArg> const &args) {
  if (!silent_ && (rank_ <= 0)) {
    std::string line = vformat(formatstr, args);
    line.push_back('\n');
    std::cout << line << std::flush;
  }
}

void Logger::print_warning(std::string_view formatstr,
                           std::vector<FormatArg> const &args) {
  if (!silent_ && (rank_ <= 0)) {
    std::string line = "Warning: ";
#ifdef XDIAG_USE_COLOR
    if (stdout_is_terminal()) {
      line = bold(colored("Warning: ", 0xFFA500)); // orange
    }
#endif
    line += vformat(formatstr, args);
    line.push_back('\n');
    std::cout << line << std::flush;
  }
}

void Logger::throw_error(std::string_view formatstr,
                         std::vector<FormatArg> const &args) {
  XDIAG_THROW(vformat(formatstr, args));
}

} // namespace xdiag::core

namespace xdiag {

core::Logger Log;
void set_verbosity(int64_t level) { Log.set_verbosity(level); }
void set_silent(bool silent) { Log.set_silent(silent); }

} // namespace xdiag

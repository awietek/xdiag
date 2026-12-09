// SPDX-FileCopyrightText: 2025 Alexander Wietek <awietek@pks.mpg.de>
//
// SPDX-License-Identifier: Apache-2.0

#include "error.hpp"

#include <iostream>

#include <xdiag/config.hpp>
#include <xdiag/core/log/format.hpp>
#include <xdiag/core/log/logger.hpp>
#include <xdiag/core/log/terminal.hpp>

namespace xdiag {

// removes the XDiag source directory from the front of a path, e.g.
// /home/user/xdiag/xdiag/core/bits/bitset.cpp -> xdiag/core/bits/bitset.cpp
static std::string cut_file(char const *file) {
  std::string path(file);
  std::string dir = std::string(XDIAG_DIRECTORY) + "/";
  if (path.compare(0, dir.size(), dir) == 0) {
    return path.substr(dir.size());
  } else {
    return path;
  }
}

Error::Error(std::string message, char const *file, char const *func,
             int64_t line)
    : message_(message), trace_({TraceEntry{func, cut_file(file), line}}) {}

Error::Error(Error const &error, char const *file, char const *func,
             int64_t line)
    : message_(error.message()), trace_(error.trace()), passed_on_(true) {
  TraceEntry entry{func, cut_file(file), line};

  // the function that threw the error is already in the trace, so it is not
  // added again when the error first passes through that same function
  TraceEntry const &origin = trace_.front();
  bool is_throwing_function = !error.passed_on_ &&
                              (entry.function == origin.function) &&
                              (entry.file == origin.file);
  if (!is_throwing_function) {
    trace_.push_back(entry);
  }
}

std::string const &Error::message() const { return message_; }
std::vector<TraceEntry> const &Error::trace() const { return trace_; }
char const *Error::what() const noexcept { return message_.c_str(); }

void error_trace(Error const &error) {

  // colors and bold only if the error is printed to a terminal
  bool use_color = false;
#ifdef XDIAG_USE_COLOR
  use_color = core::stderr_is_terminal();
#endif

  // in a distributed program the error states which rank it comes from
  std::string head = "XDiag ERROR: ";
  if (Log.rank() >= 0) {
    head = core::format("XDiag ERROR (rank {} of {}): ", Log.rank(), Log.size());
  }
  if (use_color) {
    head = core::bold(core::colored(head, 0xDC143C)); // crimson
  }

  // the report is written at once, so that ranks do not mix their lines
  std::string report = head + error.what() + "\nStacktrace (C++):\n";
  int64_t idx = 1;
  for (TraceEntry const &entry : error.trace()) {
    std::string function =
        use_color ? core::bold(entry.function) : entry.function;
    report += core::format("{:>4} {} ({}:{})\n", core::format("[{}]", idx),
                           function, entry.file, entry.line);
    ++idx;
  }
  std::cerr << report << std::flush;
}

} // namespace xdiag

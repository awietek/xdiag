// SPDX-FileCopyrightText: 2025 Alexander Wietek <awietek@pks.mpg.de>
//
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include <cstdint>
#include <string_view>
#include <vector>

#include <xdiag/core/api.hpp>
#include <xdiag/core/log/error.hpp>
#include <xdiag/core/log/format.hpp>

namespace xdiag::core {

// Prints fmt-formatted messages to standard output, one line per message.
class Logger {
public:
  Logger() = default;

  // messages with a level are printed only if level <= verbosity
  void set_verbosity(int64_t verbosity) { verbosity_ = verbosity; }
  int64_t verbosity() const { return verbosity_; }

  // a silent logger prints nothing
  void set_silent(bool silent = true) { silent_ = silent; }
  bool silent() const { return silent_; }

  // rank and number of processes of a distributed program, set by
  // xdiag::mpi::init; the rank is -1 in a program that is not distributed.
  // In a distributed program only rank 0 prints messages and warnings.
  void set_rank(int64_t rank, int64_t size) {
    rank_ = rank;
    size_ = size;
  }
  int64_t rank() const { return rank_; }
  int64_t size() const { return size_; }

  // prints the message
  template <typename... Args>
  void out(std::string_view formatstr, Args const &...args) {
    print(formatstr, {FormatArg(args)...});
  }

  // prints the message with "Warning: " in front
  template <typename... Args>
  void warn(std::string_view formatstr, Args const &...args) {
    print_warning(formatstr, {FormatArg(args)...});
  }

  // throws an xdiag::Error with the formatted message
  template <typename... Args>
  void err(std::string_view formatstr, Args const &...args) {
    throw_error(formatstr, {FormatArg(args)...});
  }

  // out and warn with a level: printed only if level <= verbosity
  template <typename... Args>
  void out(int64_t level, std::string_view formatstr, Args const &...args) {
    if (level <= verbosity_) {
      print(formatstr, {FormatArg(args)...});
    }
  }

  template <typename... Args>
  void warn(int64_t level, std::string_view formatstr, Args const &...args) {
    if (level <= verbosity_) {
      print_warning(formatstr, {FormatArg(args)...});
    }
  }

  // Log(...) is the same as Log.out(...)
  template <typename... Args>
  void operator()(std::string_view formatstr, Args const &...args) {
    out(formatstr, args...);
  }

  template <typename... Args>
  void operator()(int64_t level, std::string_view formatstr,
                  Args const &...args) {
    out(level, formatstr, args...);
  }

private:
  // formats the message and prints it as one line, unless the logger is silent
  // or the rank is not 0
  XDIAG_API void print(std::string_view formatstr,
                       std::vector<FormatArg> const &args);

  // same as print, with "Warning: " in front (colored if on a terminal)
  XDIAG_API void print_warning(std::string_view formatstr,
                               std::vector<FormatArg> const &args);

  // throws an xdiag::Error with the formatted message, prints nothing
  XDIAG_API void throw_error(std::string_view formatstr,
                             std::vector<FormatArg> const &args);

  int64_t verbosity_ = 0;
  bool silent_ = false;
  int64_t rank_ = -1;
  int64_t size_ = 1;
};

} // namespace xdiag::core

namespace xdiag {

XDIAG_API extern core::Logger Log;
XDIAG_API void set_verbosity(int64_t level);
XDIAG_API void set_silent(bool silent = true);

} // namespace xdiag

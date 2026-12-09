// SPDX-FileCopyrightText: 2025 Alexander Wietek <awietek@pks.mpg.de>
//
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include <cstdint>
#include <exception>
#include <string>
#include <vector>

#include <xdiag/core/api.hpp>

namespace xdiag {

// One line of the trace: a place where an error was thrown or passed through
struct TraceEntry {
  std::string function;
  std::string file;
  int64_t line;
};

class XDIAG_API Error : public std::exception {
public:
  // a new error, thrown at the given place
  Error(std::string message, char const *file, char const *func, int64_t line);

  // an existing error, passing through the given place
  Error(Error const &error, char const *file, char const *func, int64_t line);

  std::string const &message() const;
  std::vector<TraceEntry> const &trace() const;
  char const *what() const noexcept override;

private:
  std::string message_;
  std::vector<TraceEntry> trace_;
  bool passed_on_ = false; // whether the error has passed through a function
};

// prints the message and the trace of an error to standard error
XDIAG_API void error_trace(Error const &error);

} // namespace xdiag

// throws an xdiag::Error with the given message
#define XDIAG_THROW(message)                                                   \
  throw xdiag::Error(message, __FILE__, __func__, __LINE__)

// catches an xdiag::Error and throws it on with the current function added to
// its trace, used as: try { ... } XDIAG_CATCH
#define XDIAG_CATCH                                                            \
  catch (xdiag::Error const &xdiag_caught_error) {                             \
    throw xdiag::Error(xdiag_caught_error, __FILE__, __func__, __LINE__);      \
  }

#define XDIAG_TRY_CATCH(statement)                                             \
  try {                                                                        \
    statement;                                                                 \
  }                                                                            \
  XDIAG_CATCH

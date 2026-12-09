// SPDX-FileCopyrightText: 2025 Alexander Wietek <awietek@pks.mpg.de>
//
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include <cstdint>
#include <string>
#include <string_view>
#include <variant>
#include <vector>

#include <xdiag/core/api.hpp>
#include <xdiag/core/math/complex.hpp>

namespace xdiag::core {

// One argument of a format call: an integer, a bool, a real or complex number,
// or a string. Other types have to be converted to a string by the caller.
class FormatArg {
public:
  using value_t =
      std::variant<int64_t, bool, double, complex, std::string_view>;
  FormatArg(bool v) : value_(v) {}
  FormatArg(double v) : value_(v) {}
  FormatArg(complex v) : value_(v) {}
  FormatArg(std::string_view v) : value_(v) {}
  FormatArg(char const *v) : value_(std::string_view(v)) {}
  FormatArg(int v) : value_((int64_t)v) {}
  FormatArg(long v) : value_((int64_t)v) {}
  FormatArg(long long v) : value_((int64_t)v) {}
  FormatArg(unsigned v) : value_((int64_t)v) {}
  FormatArg(unsigned long v) : value_((int64_t)v) {}
  FormatArg(unsigned long long v) : value_((int64_t)v) {}

  value_t const &value() const { return value_; }

private:
  value_t value_;
};

// Replaces the {} fields of formatstr by the arguments, e.g.
// format("E0 = {:.4f} after {} iterations", e0, n). The format string follows
// the syntax of the fmt library (https://fmt.dev/latest/syntax).
XDIAG_API std::string vformat(std::string_view formatstr,
                              std::vector<FormatArg> const &args);

template <typename... Args>
std::string format(std::string_view formatstr, Args const &...args) {
  return vformat(formatstr, {FormatArg(args)...});
}

// Text in bold / in a color (given as 0xRRGGBB) for terminal output, e.g.
// bold(colored("Warning: ", 0xFFA500)) is a bold orange "Warning: "
XDIAG_API std::string bold(std::string_view text);
XDIAG_API std::string colored(std::string_view text, uint32_t rgb);

// Integer with thousands separators, e.g. 1234567 -> "1.234.567"
XDIAG_API std::string format_thousands(int64_t number);

} // namespace xdiag::core

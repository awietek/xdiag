// SPDX-FileCopyrightText: 2025 Alexander Wietek <awietek@pks.mpg.de>
//
// SPDX-License-Identifier: Apache-2.0

#include "format.hpp"

#define FMT_HEADER_ONLY
#include <fmt/args.h>
#include <fmt/color.h>
#include <fmt/format.h>

#include <xdiag/core/log/error.hpp>
#include <xdiag/core/utils/variant.hpp>

namespace xdiag::core {

std::string vformat(std::string_view formatstr,
                    std::vector<FormatArg> const &args) try {
  fmt::dynamic_format_arg_store<fmt::format_context> store;
  for (FormatArg const &arg : args) {
    std::visit(overload{
                   [&](complex z) {
                     store.push_back(
                         (z.imag() < 0.)
                             ? fmt::format("{}-i{}", z.real(), -z.imag())
                             : fmt::format("{}+i{}", z.real(), z.imag()));
                   },
                   [&](auto const &v) { store.push_back(v); },
               },
               arg.value());
  }
  try {
    return fmt::vformat(fmt::string_view(formatstr.data(), formatstr.size()),
                        store);
  } catch (fmt::format_error const &e) {
    XDIAG_THROW(std::string("Invalid format string \"") +
                std::string(formatstr) + "\": " + e.what());
  }
}
XDIAG_CATCH

std::string bold(std::string_view text) {
  return fmt::format(fmt::emphasis::bold, "{}", text);
}

std::string colored(std::string_view text, uint32_t rgb) {
  return fmt::format(fg(fmt::rgb(rgb)), "{}", text);
}

std::string format_thousands(int64_t number) {
  std::string str = std::to_string(number);
  int64_t first = (number < 0) ? 1 : 0; // position of the first digit
  for (int64_t pos = (int64_t)str.size() - 3; pos > first; pos -= 3) {
    str.insert(pos, ".");
  }
  return str;
}

} // namespace xdiag::core

// SPDX-FileCopyrightText: 2025 Alexander Wietek <awietek@pks.mpg.de>
//
// SPDX-License-Identifier: Apache-2.0

#include "say_hello.hpp"

#include <cstdint>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

#include <xdiag/config.hpp>
#include <xdiag/core/log/format.hpp>
#include <xdiag/core/log/logger.hpp>
#include <xdiag/core/log/terminal.hpp>

namespace xdiag {

std::string version_string() {
  std::stringstream sstr;
  sstr << "XDiag Version: " << XDIAG_VERSION << "\n";
  sstr << "Git hash     : " << git_hash() << "\n";
  sstr << "Directory    : " << XDIAG_DIRECTORY << "\n";
  sstr << "Hostname     : " << XDIAG_HOSTNAME << "\n";
  sstr << "Compiled by  : " << XDIAG_COMPILEDBY << "\n";
  return sstr.str();
}

// The logo, parts of which are colored if it is printed to a terminal:
//
//  _____     __   ______     .-./`)    ____      .-_'''-.
//  \   _\   /  / |    _ `''. \ .-.') .'  __ `.  '_( )_   \
//  .-./ ). /  '  | _ | ) _  \/ `-' \/   '  \  \|(_ o _)|  '
//  \ '_ .') .'   |( ''_'  ) | `-'`"`|___|  /  |. (_,_)/___|
// (_ (_) _) '    | . (_) `. | .---.    _.-`   ||  |  .-----.
//   /    \   \   |(_    ._) ' |   | .'   _    |'  \  '-   .'
//   `-'`-'    \  |  (_.\.' /  |   | |  _( )_  | \  `-'`   |
//  /  /   \    \ |       .'   |   | \ (_ o _) /  \        /
// '--'     '----''-----'`     '---'  '.(_,_).'    `'-...-'
void say_hello() {
  bool use_color = false;
#ifdef XDIAG_USE_COLOR
  use_color = core::stdout_is_terminal();
#endif

  // colors a piece of the logo, if colors are used
  auto paint = [use_color](std::string_view text, uint32_t rgb) {
    return use_color ? core::colored(text, rgb) : std::string(text);
  };

  // standard:     blue, orange, red, magenta, green
  // spring (0.5): 0xAFDDD5, 0xFFA700, 0xFFCCCD, 0xF56093, 0x64864A
  // icy neon (0.6):
  uint32_t c1 = 0x00F0FF; // neon cyan
  uint32_t c2 = 0xFF4FD8; // neon pink
  uint32_t c3 = 0xC8F8FF; // icy white
  uint32_t c4 = 0xA55BFF; // neon violet
  uint32_t c5 = 0x39FF14; // neon green

  std::vector<std::string> lines(9);

  lines[0] = std::string(" _____     __   ______     ") +
             paint(R"(.-./`))", c3) + std::string("    ____      .-") +
             paint("_", c5) + std::string("'''-.");

  lines[1] = std::string(R"( \   )") + paint("_", c1) +
             std::string(R"(\   /  / |    )") + paint("_", c2) +
             std::string(R"( `''. )") + paint(R"(\ .-.'))", c3) +
             std::string(R"( .'  __ `.  ')") + paint("_( )_", c5) +
             std::string(R"(   \)");

  lines[2] = std::string(R"( )") + paint(".-./ )", c1) +
             std::string(R"(. /  '  | )") + paint("_ | ) _", c2) +
             std::string(R"(  \)") + paint(R"(/ `-' \)", c3) +
             std::string(R"(/   '  \  \|)") + paint("(_ o _)", c5) +
             std::string(R"(|  ')");

  lines[3] = std::string(R"( )") + paint(R"(\ '_ .'))", c1) +
             std::string(R"( .'   |)") + paint("( ''_'  )", c2) +
             std::string(R"( | )") + paint(R"(`-'`"`)", c3) +
             std::string(R"(|___|  /  |. )") + paint("(_,_)", c5) +
             std::string(R"(/___|)");

  lines[4] = paint(R"((_ (_) _))", c1) + std::string(R"( '    | )") +
             paint(". (_) `.", c2) +
             std::string(R"( | .---.    _.-`   ||  |  .-----.)");

  lines[5] = std::string(R"(  )") + paint(R"(/    \)", c1) +
             std::string(R"(   \   |)") + paint("(_    ._)", c2) +
             std::string(R"( ' |   | .'   )") + paint("_", c4) +
             std::string(R"(    |'  \  '-   .')");

  lines[6] = std::string(R"(  )") + paint(R"(`-'`-')", c1) +
             std::string(R"(    \  |  )") + paint(R"((_.\.')", c2) +
             std::string(R"( /  |   | |  )") + paint("_( )_", c4) +
             std::string(R"(  | \  `-'`   |)");

  lines[7] = std::string(R"( /  /   \    \ |       .'   |   | \ )") +
             paint("(_ o _)", c4) + std::string(R"( /  \        /)");

  lines[8] = std::string(R"('--'     '----''-----'`     '---'  '.)") +
             paint("(_,_)", c4) + std::string(R"(.'    `'-...-')");

  std::string hello;
  for (std::string const &line : lines) {
    hello += line + "\n";
  }
  Log("{}", hello + "\n" + version_string());
}

void print_version() { Log("{}", version_string()); }

} // namespace xdiag

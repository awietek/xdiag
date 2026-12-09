// SPDX-FileCopyrightText: 2026 Alexander Wietek <awietek@pks.mpg.de>
//
// SPDX-License-Identifier: Apache-2.0

#include "blocks.hpp"

#include <cmath>
#include <cstdint>
#include <sstream>
#include <string>
#include <type_traits>

#include <extern/fmt/color.hpp>
#include <xdiag/algebra/algebra.hpp>
#include <xdiag/algebra/representation.hpp>
#include <xdiag/utils/error.hpp>
#include <xdiag/utils/format.hpp>
#include <xdiag/utils/to_string_generic.hpp>
#include <xdiag/utils/variants.hpp>

namespace xdiag {

template <typename block_t>
static RepresentationSet output_irreps(OpSum const &ops,
                                       block_t const &block_in,
                                       algebra::Algebra const &algebra) try {
  RepresentationSet in = block_in.irreps();
  RepresentationSet shift = algebra::representations(ops, in, algebra);
  return in * shift;
}
XDIAG_CATCH

template <typename block_t>
block_t block(OpSum const &ops, block_t const &block_in) try {
  RepresentationSet irreps_out =
      output_irreps(ops, block_in, algebra::symmetry_algebra(block_in));

  if (block_in.irreps().isapprox(irreps_out)) {
    return block_in;
  }
  if constexpr (std::is_same_v<block_t, Boson>) {
    // Boson carries the local dimension d explicitly in its constructor.
    return Boson(block_in.nsites(), block_in.d(), irreps_out);
  } else {
    return block_t(block_in.nsites(), irreps_out);
  }
}
XDIAG_CATCH

template Spinhalf block(OpSum const &, Spinhalf const &);
template Boson block(OpSum const &, Boson const &);
template Fermion block(OpSum const &, Fermion const &);
template Electron block(OpSum const &, Electron const &);
template tJ block(OpSum const &, tJ const &);

Block block(OpSum const &ops, Block const &block_in) try {
  // Generic visitor: the inner block(ops, b) resolves to the block<block_t>
  // template above. A block type whose template is not explicitly instantiated
  // (just above) is an undefined reference at link time.
  return std::visit([&](auto const &b) -> Block { return block(ops, b); },
                    block_in);
}
XDIAG_CATCH

bool blocks_match(OpSum const &ops, Block const &block_in,
                  Block const &block_out) try {
  return std::visit(
      [&](auto const &bin, auto const &bout) -> bool {
        if constexpr (std::is_same_v<decltype(bin), decltype(bout)>) {
          return isapprox(
              output_irreps(ops, bin, algebra::symmetry_algebra(block_in)),
              bout.irreps());
        } else { // different block types never match
          return false;
        }
      },
      block_in, block_out);
}
XDIAG_CATCH

void check_blocks_match(OpSum const &ops, Block const &block_in,
                        Block const &block_out) try {
  if (!blocks_match(ops, block_in, block_out)) {
    XDIAG_THROW("The OpSum maps the input block onto a different symmetry "
                "sector than the output block. Please check the quantum "
                "numbers of the output block.");
  }
}
XDIAG_CATCH

int64_t dim(Block const &block) {
  return std::visit([&](auto &&b) { return b.dim(); }, block);
}

int64_t size(Block const &block) {
  return std::visit([&](auto &&b) { return b.size(); }, block);
}

int64_t nsites(Block const &block) {
  return std::visit([&](auto &&b) { return b.nsites(); }, block);
}

int64_t index(Block const &block, ProductState const &pstate) {
  return std::visit([&](auto &&b) { return b.index(pstate); }, block);
}

uint64_t hash(Block const &block) {
  return std::visit(
      [&](auto &&b) {
        uint64_t h = hash_combine(0xc9d28533763b9f39,
                                  hash_fnv1((uint64_t)block.index()));
        h = hash_combine(h, hash_fnv1((uint64_t)b.nsites()));
        h = hash_combine(h, hash_fnv1((uint64_t)b.d()));
        for (auto const &irrep : b.irreps()) {
          h = hash_combine(h, hash(irrep));
        }
        return hash_finalize(h);
      },
      block);
}

bool isreal(Block const &block) {
  return std::visit([&](auto &&b) { return b.isreal(); }, block);
}

bool isapprox(Block const &b1, Block const &b2, double tol) {
  if (b1.index() != b2.index()) {
    return false; // different block type
  }
  return std::visit(
      [&](auto const &x) -> bool {
        auto const &y = std::get<std::decay_t<decltype(x)>>(b2);
        return (x.nsites() == y.nsites()) && (x.d() == y.d()) &&
               isapprox(x.irreps(), y.irreps(), tol);
      },
      b1);
}

std::ostream &operator<<(std::ostream &out, Block const &block) {
  std::visit([&](auto &&block) { out << block; }, block);
  return out;
}
std::string to_string(Block const &block) {
  return utils::to_string_generic(block);
}

// Render a ProductState with the labels appropriate to its block. The block is
// what knows how to interpret the per-site integers: spin-1/2 maps them to
// colored arrows, bosons just print the occupation numbers. Highest site first,
// matching the bit ordering.
static std::string to_string(ProductState const &state, Spinhalf const &) {
  std::stringstream ss;
  for (int64_t i = 0; i < state.size(); ++i) {
    if (state[i] == 1) { // Up
      const char *s = "\u2191";
      ss << fmt::format(fg(fmt::color::light_blue), s);
    } else { // Dn
      const char *s = "\u2193";
      ss << fmt::format(fg(fmt::color::orange), s);
    }
  }
  return ss.str();
}

static std::string to_string(ProductState const &state, Fermion const &) {
  std::stringstream ss;
  for (int64_t i = 0; i < state.size(); ++i) {
    if (state[i] == 1) { // Occ
      const char *s = "\u25CF";
      ss << fmt::format(fg(fmt::color::crimson), s);
    } else { // Emp
      const char *s = "\u25CB";
      ss << fmt::format(fg(fmt::color::gray), s);
    }
  }
  return ss.str();
}

// Bosons: occupation numbers in a fixed-width column (width set by the largest
// representable occupation d()-1, so e.g. a value of 5 lines up under 12), each
// colored on a blue->red gradient across the d() possible occupations.
static std::string to_string(ProductState const &state, Boson const &boson) {
  int64_t d = boson.d();
  int64_t max_occupation = (d > 0) ? d - 1 : 0;
  int width = static_cast<int>(std::to_string(max_occupation).size());
  std::stringstream ss;
  for (int64_t i = 0; i < state.size(); ++i) {
    int64_t v = state[i];
    double f =
        (d > 1) ? static_cast<double>(v) / static_cast<double>(d - 1) : 0.0;
    uint8_t r = static_cast<uint8_t>(std::lround(255.0 * f));
    uint8_t b = static_cast<uint8_t>(std::lround(255.0 * (1.0 - f)));
    ss << fmt::format(fg(fmt::rgb(r, 122., b)), "{:>{}}", v, width);
    if (i < state.size() - 1) {
      ss << " ";
    }
  }
  return ss.str();
}

// Electrons: local index 0 empty, 1 up, 2 dn, 3 up&dn. Up is shown as a blue
// arrow, dn as an orange arrow, double occupancy as both, empty as a dot.
static std::string to_string(ProductState const &state, Electron const &) {
  std::stringstream ss;
  for (int64_t i = 0; i < state.size(); ++i) {
    bool up = state[i] & 1;
    bool dn = state[i] & 2;
    std::string s;
    if (up && dn) {
      const char *s = "\u21C5";
      ss << fmt::format(fg(fmt::color::red), s);
    } else if (up) {
      const char *s = "\u2191";
      ss << fmt::format(fg(fmt::color::light_blue), s);
    } else if (dn) {
      const char *s = "\u2193";
      ss << fmt::format(fg(fmt::color::orange), s);
    } else { // empty
      const char *s = "\u25CB";
      ss << fmt::format(fg(fmt::color::gray), s);
    }
  }
  return ss.str();
}

// t-J: local index 0 empty, 1 up, 2 dn (no double occupancy). Up is a blue
// arrow, dn an orange arrow, empty a dot.
static std::string to_string(ProductState const &state, tJ const &) {
  std::stringstream ss;
  for (int64_t i = 0; i < state.size(); ++i) {
    if (state[i] == 1) { // up
      const char *s = "\u2191";
      ss << fmt::format(fg(fmt::color::light_blue), s);
    } else if (state[i] == 2) { // dn
      const char *s = "\u2193";
      ss << fmt::format(fg(fmt::color::orange), s);
    } else { // empty
      const char *s = "\u25CB";
      ss << fmt::format(fg(fmt::color::gray), s);
    }
  }
  return ss.str();
}

std::string to_string(ProductState const &state, Block const &block) {
  return std::visit([&](auto const &b) { return to_string(state, b); }, block);
}

} // namespace xdiag

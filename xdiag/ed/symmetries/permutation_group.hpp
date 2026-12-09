// SPDX-FileCopyrightText: 2025 Alexander Wietek <awietek@pks.mpg.de>
//
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include <ostream>
#include <string>
#include <vector>
#include <cassert>

#include <xdiag/armadillo.hpp>
#include <xdiag/symmetries/permutation.hpp>
#include <xdiag/utils/xdiag_api.hpp>

namespace xdiag {

// Finite group of site permutations with precomputed inverse and multiplication
// table. Permutations are stored column-major in a (nsites x size) matrix so
// that each permutation's entries are contiguous in memory.
class XDIAG_API PermutationGroup {
public:
  PermutationGroup() = default;
  explicit PermutationGroup(std::vector<Permutation> const &permutations);
  explicit PermutationGroup(
      arma::Mat<int64_t> const &matrix); // nsites x n_permutations, cols=perms
  PermutationGroup(int64_t *ptr, int64_t n_permutations, int64_t nsites);

  bool operator==(PermutationGroup const &rhs) const;
  bool operator!=(PermutationGroup const &rhs) const;

  int64_t size() const;
  int64_t nsites() const;

  Permutation operator[](int64_t sym) const;
  inline int64_t const *ptr(int64_t sym) const {
    assert((sym >= 0) && (sym < size()));
    return permutations_.colptr(sym);
  }

  int64_t inv(int64_t sym) const;
  int64_t multiply(int64_t s1, int64_t s2) const;

  class iterator {
  public:
    iterator(PermutationGroup const *group, int64_t idx);
    Permutation operator*() const;
    iterator &operator++();
    bool operator!=(iterator const &rhs) const;

  private:
    PermutationGroup const *group_;
    int64_t idx_;
  };

  iterator begin() const;
  iterator end() const;

private:
  arma::Mat<int64_t> permutations_; // nsites x n_permutations
  std::vector<int64_t> inv_;
  arma::Mat<int64_t> multiply_;
};

XDIAG_API int64_t nsites(PermutationGroup const &group);
XDIAG_API int64_t size(PermutationGroup const &group);
XDIAG_API PermutationGroup subgroup(PermutationGroup const &group,
                                    std::vector<int64_t> const &symmetries);
XDIAG_API std::ostream &operator<<(std::ostream &out,
                                   PermutationGroup const &group);
XDIAG_API std::string to_string(PermutationGroup const &group);
XDIAG_API uint64_t hash(PermutationGroup const &group);

} // namespace xdiag

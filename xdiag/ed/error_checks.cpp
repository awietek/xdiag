// SPDX-FileCopyrightText: 2025 Alexander Wietek <awietek@pks.mpg.de>
//
// SPDX-License-Identifier: Apache-2.0

#include "error_checks.hpp"

#include <limits>

#include <extern/fmt/format.hpp>

#include <xdiag/core/log/error.hpp>
#include <xdiag/core/math/ipow.hpp>
#include <xdiag/linalg/armadillo.hpp>

namespace xdiag {

void check_dimension_reasonable(int64_t dim) try {
  int64_t max_exponent = 14;
  if (dim > core::ipow(10, max_exponent)) {
    XDIAG_THROW(fmt::format("Dimension of requested block larger than 10^{}",
                            max_exponent));
  }
}
XDIAG_CATCH

void check_dimension_works_with_blas_int_size(int64_t dim) try {
  // Backend 32 bit Blas implementation
  if ((sizeof(arma::blas_int) == 4) && (dim > ((int64_t)1 << 31) - 2)) {
    XDIAG_THROW("Trying to create a block whose dimension is too large for the "
                "backend BLAS routines. Your backend BLAS routines have a 32 "
                "bit interface, and a vector beyond a dimension of 2^31 cannot "
                "be represented. If you want to still perform this "
                "calculation, you will need to compile XDiag with a 64 bit "
                "backend, for example the ILP64 interface of IntelMKL.");
  }
  // Backend 64 bit Blas implementation
  else if ((sizeof(arma::blas_int) == 8) && (dim > ((int64_t)1 << 62) - 2)) {
    XDIAG_THROW(
        "Trying to create a block whose dimension is too large for the "
        "backend BLAS routines. The block dimension requested is larger than"
        "2^63 which anyway is not feasible");
  }
}
XDIAG_CATCH

template <typename bit_t> void check_nsites_work_with_bits(int64_t nsites) try {
  int64_t n_bits = std::numeric_limits<bit_t>::digits;
  if (nsites > n_bits) {
    XDIAG_THROW(
        fmt::format("Cannot encode basis with nsites={} using only {} bits. "
                    "Consider using a different backend if possible.",
                    nsites, n_bits));
  }
}
XDIAG_CATCH

template void check_nsites_work_with_bits<uint32_t>(int64_t nsites);
template void check_nsites_work_with_bits<uint64_t>(int64_t nsites);

} // namespace xdiag

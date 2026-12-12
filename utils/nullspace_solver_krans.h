#ifndef UTILS_NULLSPACE_SOLVER_KRANS_H
#define UTILS_NULLSPACE_SOLVER_KRANS_H

#ifdef USE_KRANS

#include <algorithm>
#include <cstddef>

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include <krans/Solvers/LOBPCGSolver.hpp>
#include <krans/adapters/eigen/EigenSparseMatrixAdapter.hpp>
#include <krans/adapters/eigen/EigenVectorAdapter.hpp>
#include <krans/adapters/eigen/EigenVectorFactory.hpp>

#include "nullspace_error.h"
#include "nullspace_solver_qr.h" // null_space (QR) + RREF/GramSchmidt/SignConvention

namespace utils
{
  // Right null space of EA via the matrix-free block LOBPCG solver from libkrans
  // (krans). Drop-in sibling of null_space (QR): same canonicalization and the
  // same scale-aware post-solve residual limit (nullspace_residual_limit).
  inline Eigen::MatrixXd null_space_krans(const Eigen::SparseMatrix<double>& EA,
                                        int nullity)
  {
    const auto n = EA.cols();

    // Mirror null_space_slepc's QR fall-backs for small / block-heavy cases:
    if (EA.size() < 10000) return null_space(EA);
    if (n <= 5 * nullity) return null_space(EA);

    // Matrix-free LOBPCG on N = EA^T EA. libkrans keeps no global state and
    // allocates per-call vectors, so (unlike the SLEPc backend) concurrent
    // calls are safe and no omp critical section is required.
    krans::EigenSparseMatrixAdapter A(EA);
    krans::EigenVectorFactory vf(static_cast<std::size_t>(n));

    krans::solvers::LOBPCGOptions opt;
    opt.nev = static_cast<std::size_t>(nullity);
    opt.nullity_known = nullity; // stop exactly at the target
    opt.block_size =
        std::max<std::size_t>(static_cast<std::size_t>(nullity) + 8, 16);
    opt.tol_abs = 1e-14;
    opt.tol_rel = 1e-14;

    decltype(krans::solvers::find_nullspace_lobpcg(A, vf, opt)) basis;
    try
    {
      basis = krans::solvers::find_nullspace_lobpcg(A, vf, opt);
    }
    catch (const std::exception&)
    {
      return null_space(EA);
    }

    // Under-converged -> fall back to the exact QR solver.
    if (static_cast<int>(basis.size()) < nullity) return null_space(EA);

    Eigen::MatrixXd res(n, nullity);
    for (int i = 0; i < nullity; i++)
      res.col(i) = dynamic_cast<krans::EigenVectorAdapter&>(*basis[i]).view();

    // Same canonicalization helper and tolerances as null_space (QR).
    canonicalize_nullspace(res);

    // Reject rank loss (GramSchmidt zeroing a dependent column) or non-finite
    // output before checking EA * res, since EA * 0 == 0 would pass otherwise.
    if (!res.allFinite()) return null_space(EA);
    for (int i = 0; i < nullity; i++)
      if (std::abs(res.col(i).norm() - 1.0) > 1e-6) return null_space(EA);

    // Inaccurate result -> fall back to QR (graceful; no abort/assert, since
    // this is an opt-in iterative path).
    if (nullspace_error(EA, res) >= nullspace_residual_limit(EA))
      return null_space(EA);

    return res;
  }
} // namespace utils

#endif // USE_KRANS

#endif

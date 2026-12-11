#ifndef U3LIB_U3_U9COEFFS_H
#define U3LIB_U3_U9COEFFS_H 

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstring>
#include <iostream>
#include <map>
#include <span>
#include <utility>
#include <vector>

#ifdef TIME_U3U9
#include <chrono>
#endif

#include <Eigen/Dense>

#include "U3decomposition.h"
#include "U3_U6Z6Coeffs.h"
#include "U3basis.h"
#include "internal/U3analytical.h"

#include <ND.h>
#include <so3Coeffs/SO3_CGC.h>
#include <so3Coeffs/SO3_Racah.h>

namespace u3
{
  namespace detail
  {
    // Two-GEMM dynamic-order contractor for U(3) 9-irrep recoupling:
    //   U(d,e,c,a,b,f) += sum_{x,y,z} Z6(a,y,d,x) * U6_1(x,z,e,f) * U6_2(y,z,b,c)
    // where (a,b,c,d,e,f) = (rAB, rCD, rAB_CD, rAC, rBD, rAC_BD) and
    // (x,y,z) = (rAC_B, rAB_C, rABC_D).
    //
    // For each intermediate irrep, picks whichever pairwise order (contract x,
    // y, or z first) minimizes the 2-GEMM flop count, dropping the largest of
    // (x,y,z) from the 6-outer-index GEMM. Accumulates directly into native
    // GEMM output layouts (lazily allocated) and permutes into U once at the end.
    class U9Contractor
    {
      using RowMatXd =
          Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
      using RowMatMap = Eigen::Map<RowMatXd>;
      using ConstRowMatMap = Eigen::Map<const RowMatXd>;

      size_t a_, b_, c_, d_, e_, f_;
      size_t out_size_;

      std::vector<double> accA_; // (b*c) x (d*a*e*f)
      std::vector<double> accB_; // (e*f) x (a*d*b*c)
      std::vector<double> accC_; // (a*d) x (e*f*b*c)

      // Reusable scratch buffers (monotonically growing capacity across i).
      std::vector<double> buf1_, buf2_, buf3_, buf4_;

    public:
      U9Contractor(int a, int b, int c, int d, int e, int f)
          : a_(static_cast<size_t>(a)),
            b_(static_cast<size_t>(b)),
            c_(static_cast<size_t>(c)),
            d_(static_cast<size_t>(d)),
            e_(static_cast<size_t>(e)),
            f_(static_cast<size_t>(f)),
            out_size_(a_ * b_ * c_ * d_ * e_ * f_)
      {}

      void accumulate(const double* z6, const double* u1, const double* u2,
                      int xi, int yi, int zi)
      {
        const size_t x = static_cast<size_t>(xi);
        const size_t y = static_cast<size_t>(yi);
        const size_t z = static_cast<size_t>(zi);

        // Scalar fast path (most frequent case for multiplicity-1 channels).
        if (out_size_ == 1 && x == 1 && y == 1 && z == 1)
        {
          if (accA_.empty()) accA_.assign(1, 0.0);
          accA_[0] += z6[0] * u1[0] * u2[0];
          return;
        }

        const size_t ad = a_ * d_;
        const size_t bc = b_ * c_;
        const size_t ef = e_ * f_;
        const size_t xyz = x * y * z;

        // Exact 2-GEMM multiply-add counts for the three contraction orders.
        const size_t costA = (ad * ef) * xyz + out_size_ * (y * z);
        const size_t costB = (ad * bc) * xyz + out_size_ * (x * z);
        const size_t costC = (bc * ef) * xyz + out_size_ * (x * y);

        if (costA <= costB && costA <= costC)
        {
          // Order A: contract x first (zero-copy Z6 * U6_1), then (y,z) with U6_2.
          // T1(a, y, d, z, e, f) = Z6[(a*y*d), x] * U6_1[x, (z*e*f)]
          const size_t t1_rows = a_ * y * d_;
          const size_t t1_cols = z * ef;
          buf1_.resize(t1_rows * t1_cols);
          RowMatMap T1(buf1_.data(), t1_rows, t1_cols);
          T1.noalias() = ConstRowMatMap(z6, t1_rows, x) *
                         ConstRowMatMap(u1, x, t1_cols);

          // Permute T1(a, y, d, z, e, f) -> T1p(y, z, d, a, e, f), contiguous in (e,f).
          const size_t yz = y * z;
          const size_t daef = d_ * a_ * ef;
          buf2_.resize(yz * daef);
          for (size_t ia = 0; ia < a_; ++ia)
            for (size_t iy = 0; iy < y; ++iy)
              for (size_t id = 0; id < d_; ++id)
              {
                const double* src_base =
                    buf1_.data() + ((ia * y + iy) * d_ + id) * t1_cols;
                const size_t dst_da = (id * a_ + ia) * ef;
                for (size_t iz = 0; iz < z; ++iz)
                {
                  std::memcpy(buf2_.data() + (iy * z + iz) * daef + dst_da,
                              src_base + iz * ef, ef * sizeof(double));
                }
              }

          // accA[(b*c), (d*a*e*f)] += U6_2[(y*z), (b*c)]^T * T1p[(y*z), (d*a*e*f)]
          if (accA_.empty()) accA_.assign(out_size_, 0.0);
          RowMatMap outA(accA_.data(), bc, daef);
          outA.noalias() += ConstRowMatMap(u2, yz, bc).transpose() *
                            ConstRowMatMap(buf2_.data(), yz, daef);
        }
        else if (costB <= costC)
        {
          // Order B: contract y first (Z6p * U6_2), then (x,z) with U6_1.
          // Permute Z6(a, y, d, x) -> Z6p(a, d, x, y).
          const size_t adx = ad * x;
          buf3_.resize(adx * y);
          for (size_t ia = 0; ia < a_; ++ia)
            for (size_t iy = 0; iy < y; ++iy)
              for (size_t id = 0; id < d_; ++id)
              {
                const double* src = z6 + ((ia * y + iy) * d_ + id) * x;
                double* dst = buf3_.data() + (ia * d_ + id) * x * y + iy;
                for (size_t ix = 0; ix < x; ++ix)
                  dst[ix * y] = src[ix];
              }

          // T1(a, d, x, z, b, c) = Z6p[(a*d*x), y] * U6_2[y, (z*b*c)]
          const size_t t1_cols = z * bc;
          buf1_.resize(adx * t1_cols);
          RowMatMap T1(buf1_.data(), adx, t1_cols);
          T1.noalias() = ConstRowMatMap(buf3_.data(), adx, y) *
                         ConstRowMatMap(u2, y, t1_cols);

          // Permute T1(a, d, x, z, b, c) -> T1p(x, z, a, d, b, c), contiguous in (b,c).
          const size_t xz = x * z;
          const size_t adbc = ad * bc;
          buf2_.resize(xz * adbc);
          for (size_t iad = 0; iad < ad; ++iad)
            for (size_t ix = 0; ix < x; ++ix)
            {
              const double* src_base =
                  buf1_.data() + (iad * x + ix) * t1_cols;
              const size_t dst_ad = iad * bc;
              for (size_t iz = 0; iz < z; ++iz)
              {
                std::memcpy(buf2_.data() + (ix * z + iz) * adbc + dst_ad,
                            src_base + iz * bc, bc * sizeof(double));
              }
            }

          // accB[(e*f), (a*d*b*c)] += U6_1[(x*z), (e*f)]^T * T1p[(x*z), (a*d*b*c)]
          if (accB_.empty()) accB_.assign(out_size_, 0.0);
          RowMatMap outB(accB_.data(), ef, adbc);
          outB.noalias() += ConstRowMatMap(u1, xz, ef).transpose() *
                            ConstRowMatMap(buf2_.data(), xz, adbc);
        }
        else
        {
          // Order C: contract z first (U1p * U2p), then (x,y) with Z6p.
          // Permute U6_1(x, z, e, f) -> U1p(x, e, f, z).
          const size_t xef = x * ef;
          buf3_.resize(xef * z);
          for (size_t ix = 0; ix < x; ++ix)
            for (size_t iz = 0; iz < z; ++iz)
            {
              const double* src = u1 + (ix * z + iz) * ef;
              double* dst = buf3_.data() + ix * ef * z + iz;
              for (size_t ief = 0; ief < ef; ++ief)
                dst[ief * z] = src[ief];
            }

          // Permute U6_2(y, z, b, c) -> U2p(z, y, b, c), contiguous in (b,c).
          const size_t ybc = y * bc;
          buf4_.resize(z * ybc);
          for (size_t iy = 0; iy < y; ++iy)
            for (size_t iz = 0; iz < z; ++iz)
            {
              std::memcpy(buf4_.data() + (iz * y + iy) * bc,
                          u2 + (iy * z + iz) * bc, bc * sizeof(double));
            }

          // T1(x, e, f, y, b, c) = U1p[(x*e*f), z] * U2p[z, (y*b*c)]
          buf1_.resize(xef * ybc);
          RowMatMap T1(buf1_.data(), xef, ybc);
          T1.noalias() = ConstRowMatMap(buf3_.data(), xef, z) *
                         ConstRowMatMap(buf4_.data(), z, ybc);

          // Permute T1(x, e, f, y, b, c) -> T1p(x, y, e, f, b, c), contiguous in (b,c).
          const size_t xy = x * y;
          const size_t efbc = ef * bc;
          buf2_.resize(xy * efbc);
          for (size_t ix = 0; ix < x; ++ix)
            for (size_t ief = 0; ief < ef; ++ief)
            {
              const double* src_base =
                  buf1_.data() + (ix * ef + ief) * ybc;
              const size_t dst_ef = ief * bc;
              for (size_t iy = 0; iy < y; ++iy)
              {
                std::memcpy(buf2_.data() + (ix * y + iy) * efbc + dst_ef,
                            src_base + iy * bc, bc * sizeof(double));
              }
            }

          // Permute Z6(a, y, d, x) -> Z6p(a, d, x, y).
          buf3_.resize(ad * xy);
          for (size_t ia = 0; ia < a_; ++ia)
            for (size_t iy = 0; iy < y; ++iy)
              for (size_t id = 0; id < d_; ++id)
              {
                const double* src = z6 + ((ia * y + iy) * d_ + id) * x;
                double* dst = buf3_.data() + (ia * d_ + id) * xy + iy;
                for (size_t ix = 0; ix < x; ++ix)
                  dst[ix * y] = src[ix];
              }

          // accC[(a*d), (e*f*b*c)] += Z6p[(a*d), (x*y)] * T1p[(x*y), (e*f*b*c)]
          if (accC_.empty()) accC_.assign(out_size_, 0.0);
          RowMatMap outC(accC_.data(), ad, efbc);
          outC.noalias() += ConstRowMatMap(buf3_.data(), ad, xy) *
                            ConstRowMatMap(buf2_.data(), xy, efbc);
        }
      }

      // Scatter accumulated native-layout buffers into U(d, e, c, a, b, f).
      template <typename U9Array>
      void finalize(U9Array& U) const
      {
        const size_t bc = b_ * c_;
        const size_t ef = e_ * f_;

        if (!accA_.empty())
        {
          // accA layout: (b, c, d, a, e, f) -> U layout: (d, e, c, a, b, f)
          const size_t daef = d_ * a_ * ef;
          for (size_t ib = 0; ib < b_; ++ib)
            for (size_t ic = 0; ic < c_; ++ic)
            {
              const double* blk = accA_.data() + (ib * c_ + ic) * daef;
              for (size_t id = 0; id < d_; ++id)
                for (size_t ia = 0; ia < a_; ++ia)
                {
                  const double* src = blk + (id * a_ + ia) * ef;
                  for (size_t ie = 0; ie < e_; ++ie)
                  {
                    const size_t u_base =
                        ((((id * e_ + ie) * c_ + ic) * a_ + ia) * b_ + ib) * f_;
                    for (size_t iff = 0; iff < f_; ++iff)
                      U[u_base + iff] += src[ie * f_ + iff];
                  }
                }
            }
        }

        if (!accB_.empty())
        {
          // accB layout: (e, f, a, d, b, c) -> U layout: (d, e, c, a, b, f)
          const size_t adbc = a_ * d_ * bc;
          for (size_t ie = 0; ie < e_; ++ie)
            for (size_t iff = 0; iff < f_; ++iff)
            {
              const double* blk = accB_.data() + (ie * f_ + iff) * adbc;
              for (size_t ia = 0; ia < a_; ++ia)
                for (size_t id = 0; id < d_; ++id)
                {
                  const double* src = blk + (ia * d_ + id) * bc;
                  for (size_t ib = 0; ib < b_; ++ib)
                    for (size_t ic = 0; ic < c_; ++ic)
                    {
                      const size_t u_idx =
                          ((((id * e_ + ie) * c_ + ic) * a_ + ia) * b_ + ib) *
                              f_ +
                          iff;
                      U[u_idx] += src[ib * c_ + ic];
                    }
                }
            }
        }

        if (!accC_.empty())
        {
          // accC layout: (a, d, e, f, b, c) -> U layout: (d, e, c, a, b, f)
          const size_t efbc = ef * bc;
          for (size_t ia = 0; ia < a_; ++ia)
            for (size_t id = 0; id < d_; ++id)
            {
              const double* blk = accC_.data() + (ia * d_ + id) * efbc;
              for (size_t ie = 0; ie < e_; ++ie)
                for (size_t iff = 0; iff < f_; ++iff)
                {
                  const double* src = blk + (ie * f_ + iff) * bc;
                  for (size_t ib = 0; ib < b_; ++ib)
                    for (size_t ic = 0; ic < c_; ++ic)
                    {
                      const size_t u_idx =
                          ((((id * e_ + ie) * c_ + ic) * a_ + ia) * b_ + ib) *
                              f_ +
                          iff;
                      U[u_idx] += src[ib * c_ + ic];
                    }
                }
            }
        }
      }
    };

    // Fetch a U(3) U6 coefficient (cached or direct depending on build flags).
    inline U3U6<coeffs_t>
    fetch_u3u6(const u3::irrep& A, const u3::irrep& B, const u3::irrep& ABC,
               const u3::irrep& C, const u3::irrep& AB, int rAB, int rAB_C,
               const u3::irrep& BC, int rBC, int rA_BC)
    {
#if defined(U3LIB_ENABLE_U3U6_CACHE) && defined(U3LIB_ENABLE_U3Z6_CACHE)
      return u3::u3u6db().get_U3U6(A, B, ABC, C, AB, rAB, rAB_C, BC, rBC,
                                   rA_BC);
#else
      auto gA = u3::gelfandBasis(A), gB = u3::gelfandBasis(B),
           gABC = u3::gelfandBasis(ABC), gC = u3::gelfandBasis(C),
           gAB = u3::gelfandBasis(AB), gBC = u3::gelfandBasis(BC);
      return u3::U6(A, gA, B, gB, ABC, gABC, C, gC, AB, gAB, rAB, rAB_C, BC,
                    gBC, rBC, rA_BC);
#endif
    }

    // Fetch a U(3) Z6 coefficient (cached or direct depending on build flags).
    inline U3Z6<coeffs_t>
    fetch_u3z6(const u3::irrep& B, const u3::irrep& A, const u3::irrep& ABC,
               const u3::irrep& C, const u3::irrep& AB, int rAB, int rAB_C,
               const u3::irrep& AC, int rAC, int rAC_B)
    {
#if defined(U3LIB_ENABLE_U3U6_CACHE) && defined(U3LIB_ENABLE_U3Z6_CACHE)
      return u3::u3z6db().get_U3Z6(B, A, ABC, C, AB, rAB, rAB_C, AC, rAC,
                                   rAC_B);
#else
      auto gB = u3::gelfandBasis(B), gA = u3::gelfandBasis(A),
           gABC = u3::gelfandBasis(ABC), gC = u3::gelfandBasis(C),
           gAB = u3::gelfandBasis(AB), gAC = u3::gelfandBasis(AC);
      return u3::Z6(B, gB, A, gA, ABC, gABC, C, gC, AB, gAB, rAB, rAB_C, AC,
                    gAC, rAC, rAC_B);
#endif
    }

    // Fetch the m x m interchange matrix Phi(X, Y; Z) = Z6(X, 0, Z, Y; X, Y)
    // mapping |(X x Y)_a> -> sum_b Phi(a, b) |(Y x X)_b>.
    // For m == 1, avoids any Z6 call using the closed-form phase Phi_3(X, Y; Z).
    inline U3Z6<coeffs_t>
    fetch_u3phi(const u3::irrep& X, const u3::irrep& Y, const u3::irrep& Z,
                int m)
    {
      if (m == 1)
      {
        U3Z6<coeffs_t> p(1, 1, 1, 1);
        p[0] = phi3(X, Y, Z);
        return p;
      }
      const u3::irrep z3(0, 0);
      return fetch_u3z6(X, z3, Z, Y, X, 1, m, Y, 1, m);
    }

    // Fill an m x m identity block into a U3U9 buffer (zero-initialized).
    inline void fill_u9_identity_pair(
        U3U9<coeffs_t>& U, int rAC, int rBD, int rAB_CD, int rAB, int rCD,
        int rAC_BD, int mode)
    {
      // mode selects which pair of multiplicity axes carries the m x m identity
      // in layout U(d=rAC, e=rBD, c=rAB_CD, a=rAB, b=rCD, f=rAC_BD):
      //   0: B=D=0 -> (d, c)   1: A=C=0 -> (e, c)   2: A=B=0 -> (b, f)
      //   3: C=D=0 -> (a, f)   4: B=C=0 -> (c, f)
      if (mode == 0)
      {
        for (int i = 0; i < rAC; ++i) U(i, 0, i, 0, 0, 0) = 1.0;
      }
      else if (mode == 1)
      {
        for (int i = 0; i < rBD; ++i) U(0, i, i, 0, 0, 0) = 1.0;
      }
      else if (mode == 2)
      {
        for (int i = 0; i < rCD; ++i) U(0, 0, 0, 0, i, i) = 1.0;
      }
      else if (mode == 3)
      {
        for (int i = 0; i < rAB; ++i) U(0, 0, 0, i, 0, i) = 1.0;
      }
      else
      {
        for (int i = 0; i < rAB_CD; ++i) U(0, 0, i, 0, 0, i) = 1.0;
      }
    }

    // Check if any of the 9 irreps is SU(3)-scalar and compute U9 in O(1)
    // 6-irrep calls without summing over intermediate irreps.
    // Returns true if handled (U is populated); false if all 9 are non-scalar.
    inline bool
    try_u3u9_zero(const u3::irrep& A, const u3::irrep& B, const u3::irrep& C,
                  const u3::irrep& D, const u3::irrep& AB, const u3::irrep& CD,
                  const u3::irrep& AC, const u3::irrep& BD,
                  const u3::irrep& ABCD, int rAB, int rCD, int rAB_CD, int rAC,
                  int rBD, int rAC_BD, U3U9<coeffs_t>& U)
    {
      const bool zA = is_scalar(A), zB = is_scalar(B), zC = is_scalar(C),
                 zD = is_scalar(D);
      const bool zAB = is_scalar(AB), zCD = is_scalar(CD), zAC = is_scalar(AC),
                 zBD = is_scalar(BD), zABCD = is_scalar(ABCD);
      if (!(zA || zB || zC || zD || zAB || zCD || zAC || zBD || zABCD))
        return false;

      // Two-zero pairs of {A, B, C, D} (all multiplicities):
      if (zB && zD) { fill_u9_identity_pair(U, rAC, rBD, rAB_CD, rAB, rCD, rAC_BD, 0); return true; }
      if (zA && zC) { fill_u9_identity_pair(U, rAC, rBD, rAB_CD, rAB, rCD, rAC_BD, 1); return true; }
      if (zA && zB) { fill_u9_identity_pair(U, rAC, rBD, rAB_CD, rAB, rCD, rAC_BD, 2); return true; }
      if (zC && zD) { fill_u9_identity_pair(U, rAC, rBD, rAB_CD, rAB, rCD, rAC_BD, 3); return true; }
      if (zB && zC) { fill_u9_identity_pair(U, rAC, rBD, rAB_CD, rAB, rCD, rAC_BD, 4); return true; }
      if (zA && zD)
      {
        const auto phi = fetch_u3phi(B, C, ABCD, rAB_CD);
        for (int ic = 0; ic < rAB_CD; ++ic)
          for (int iff = 0; iff < rAC_BD; ++iff)
            U(0, 0, ic, 0, 0, iff) = phi(0, ic, 0, iff);
        return true;
      }

      // Single-zero reductions (all 9 positions, all multiplicities):
      if (zD)
      {
        // D = 0 -> unique ABC = ABCD: 1 Z6
        const auto z6 = fetch_u3z6(B, A, ABCD, C, AB, rAB, rAB_CD, AC, rAC, rAC_BD);
        for (int d = 0; d < rAC; ++d)
          for (int c = 0; c < rAB_CD; ++c)
            for (int a = 0; a < rAB; ++a)
              for (int f = 0; f < rAC_BD; ++f)
                U(d, 0, c, a, 0, f) = z6(a, c, d, f);
        return true;
      }
      if (zB)
      {
        // B = 0 -> unique ABC = AC: 1 U6
        const auto u6 = fetch_u3u6(A, C, ABCD, D, AC, rAC, rAC_BD, CD, rCD, rAB_CD);
        for (int d = 0; d < rAC; ++d)
          for (int c = 0; c < rAB_CD; ++c)
            for (int b = 0; b < rCD; ++b)
              for (int f = 0; f < rAC_BD; ++f)
                U(d, 0, c, 0, b, f) = u6(d, f, b, c);
        return true;
      }
      if (zC)
      {
        // C = 0 -> unique ABC = AB: 1 U6
        const auto u6 = fetch_u3u6(A, B, ABCD, D, AB, rAB, rAB_CD, BD, rBD, rAC_BD);
        for (int e = 0; e < rBD; ++e)
          for (int c = 0; c < rAB_CD; ++c)
            for (int a = 0; a < rAB; ++a)
              for (int f = 0; f < rAC_BD; ++f)
                U(0, e, c, a, 0, f) = u6(a, c, e, f);
        return true;
      }
      if (zA)
      {
        // A = 0 -> 1 Z6(C, D, ABCD, B; CD, BD) conjugated by four Phi matrices
        const auto z6_core = fetch_u3z6(C, D, ABCD, B, CD, rCD, rAB_CD, BD, rBD, rAC_BD);
        if (rCD == 1 && rAB_CD == 1 && rBD == 1 && rAC_BD == 1)
        {
          U(0, 0, 0, 0, 0, 0) =
              phi3(C, D, CD) * phi3(B, CD, ABCD) * phi3(D, B, BD) *
              phi3(BD, C, ABCD) * z6_core(0, 0, 0, 0);
          return true;
        }
        const auto pCD = fetch_u3phi(C, D, CD, rCD);
        const auto pBCD = fetch_u3phi(B, CD, ABCD, rAB_CD);
        const auto pDB = fetch_u3phi(D, B, BD, rBD);
        const auto pBDC = fetch_u3phi(BD, C, ABCD, rAC_BD);
        for (int e = 0; e < rBD; ++e)
          for (int c = 0; c < rAB_CD; ++c)
            for (int b = 0; b < rCD; ++b)
              for (int f = 0; f < rAC_BD; ++f)
              {
                double val = 0.0;
                for (int bp = 0; bp < rCD; ++bp)
                  for (int cp = 0; cp < rAB_CD; ++cp)
                    for (int ep = 0; ep < rBD; ++ep)
                      for (int fp = 0; fp < rAC_BD; ++fp)
                        val += pCD(0, b, 0, bp) * pBCD(0, c, 0, cp) *
                               z6_core(bp, cp, ep, fp) *
                               pDB(0, ep, 0, e) * pBDC(0, fp, 0, f);
                U(0, e, c, 0, b, f) = val;
              }
        return true;
      }
      const u3::irrep z3(0, 0);
      if (zAB)
      {
        // AB = 0 -> B = A*, ABCD = CD, unique ABC = C
        const int rAC_B = u3::Rho(AC, B, C);
        const auto z6 = fetch_u3z6(B, A, C, C, z3, 1, 1, AC, rAC, rAC_B);
        const auto u6 = fetch_u3u6(AC, B, CD, D, C, rAC_B, rCD, BD, rBD, rAC_BD);
        for (int d = 0; d < rAC; ++d)
          for (int e = 0; e < rBD; ++e)
            for (int b = 0; b < rCD; ++b)
              for (int f = 0; f < rAC_BD; ++f)
              {
                double val = 0.0;
                for (int x = 0; x < rAC_B; ++x)
                  val += z6(0, 0, d, x) * u6(x, b, e, f);
                U(d, e, 0, 0, b, f) = val;
              }
        return true;
      }
      if (zAC)
      {
        // AC = 0 -> transpose of AB = 0 (C = A*, ABCD = BD, unique ABC' = B)
        const int rAB_C = u3::Rho(AB, C, B);
        const auto z6 = fetch_u3z6(C, A, B, B, z3, 1, 1, AB, rAB, rAB_C);
        const auto u6 = fetch_u3u6(AB, C, BD, D, B, rAB_C, rBD, CD, rCD, rAB_CD);
        for (int e = 0; e < rBD; ++e)
          for (int c = 0; c < rAB_CD; ++c)
            for (int a = 0; a < rAB; ++a)
              for (int b = 0; b < rCD; ++b)
              {
                double val = 0.0;
                for (int x = 0; x < rAB_C; ++x)
                  val += z6(0, 0, a, x) * u6(x, e, b, c);
                U(0, e, c, a, b, 0) = val;
              }
        return true;
      }
      if (zCD)
      {
        // CD = 0 -> row-swap to AB = 0 (D = C*, ABCD = AB) + 2 Phi matrices
        const int rAC_D = u3::Rho(AC, D, A);
        const auto z6 = fetch_u3z6(D, C, A, A, z3, 1, 1, AC, rAC, rAC_D);
        const auto u6 = fetch_u3u6(AC, D, AB, B, A, rAC_D, rAB, BD, rBD, rAC_BD);
        const auto pCA = fetch_u3phi(C, A, AC, rAC);
        const auto pDB = fetch_u3phi(D, B, BD, rBD);
        for (int d = 0; d < rAC; ++d)
          for (int e = 0; e < rBD; ++e)
            for (int a = 0; a < rAB; ++a)
              for (int f = 0; f < rAC_BD; ++f)
              {
                double val = 0.0;
                for (int dp = 0; dp < rAC; ++dp)
                  for (int ep = 0; ep < rBD; ++ep)
                  {
                    double u_ab0 = 0.0;
                    for (int x = 0; x < rAC_D; ++x)
                      u_ab0 += z6(0, 0, dp, x) * u6(x, a, ep, f);
                    val += pCA(0, dp, 0, d) * pDB(0, ep, 0, e) * u_ab0;
                  }
                U(d, e, 0, a, 0, f) = val;
              }
        return true;
      }
      if (zBD)
      {
        // BD = 0 -> transpose of CD = 0 (D = B*, ABCD = AC) + 2 Phi matrices
        const int rAB_D = u3::Rho(AB, D, A);
        const auto z6 = fetch_u3z6(D, B, A, A, z3, 1, 1, AB, rAB, rAB_D);
        const auto u6 = fetch_u3u6(AB, D, AC, C, A, rAB_D, rAC, CD, rCD, rAB_CD);
        const auto pBA = fetch_u3phi(B, A, AB, rAB);
        const auto pDC = fetch_u3phi(D, C, CD, rCD);
        for (int d = 0; d < rAC; ++d)
          for (int c = 0; c < rAB_CD; ++c)
            for (int a = 0; a < rAB; ++a)
              for (int b = 0; b < rCD; ++b)
              {
                double val = 0.0;
                for (int ap = 0; ap < rAB; ++ap)
                  for (int bp = 0; bp < rCD; ++bp)
                  {
                    double u_ab0 = 0.0;
                    for (int x = 0; x < rAB_D; ++x)
                      u_ab0 += z6(0, 0, ap, x) * u6(x, d, bp, c);
                    val += pBA(0, ap, 0, a) * pDC(0, bp, 0, b) * u_ab0;
                  }
                U(d, 0, c, a, b, 0) = val;
              }
        return true;
      }
      // ABCD = 0 -> unique intermediate ABC = D*
      {
        const u3::irrep ABC = D.conjugate();
        const int x_max = u3::Rho(AC, B, ABC);
        const int y_max = u3::Rho(AB, C, ABC);
        const auto u6_1 = fetch_u3u6(AC, B, z3, D, ABC, x_max, 1, BD, rBD, 1);
        const auto u6_2 = fetch_u3u6(AB, C, z3, D, ABC, y_max, 1, CD, rCD, 1);
        const auto z6 = fetch_u3z6(B, A, ABC, C, AB, rAB, y_max, AC, rAC, x_max);
        for (int d = 0; d < rAC; ++d)
          for (int e = 0; e < rBD; ++e)
            for (int a = 0; a < rAB; ++a)
              for (int b = 0; b < rCD; ++b)
              {
                double val = 0.0;
                for (int x = 0; x < x_max; ++x)
                  for (int y = 0; y < y_max; ++y)
                    val += z6(a, y, d, x) * u6_1(x, 0, e, 0) * u6_2(y, 0, b, 0);
                U(d, e, 0, a, b, 0) = val;
              }
        return true;
      }
    }
  } // namespace detail

  // input by users: u3a, u3b, u3c, u3d, u3ab, u3cd, u3ac, u3bd, u3abcd
  // all normalized
  inline auto
  U9(const u3::irrep& u3A, const std::vector<u3::gelfand>& gArrA,
     const u3::irrep& u3B, const std::vector<u3::gelfand>& gArrB,
     const u3::irrep& u3C, const std::vector<u3::gelfand>& gArrC,
     const u3::irrep& u3D, const std::vector<u3::gelfand>& gArrD,
     const u3::irrep& u3AB, const std::vector<u3::gelfand>& gArrAB,
     const u3::irrep& u3CD, const std::vector<u3::gelfand>& gArrCD,
     const u3::irrep& u3AC, const std::vector<u3::gelfand>& gArrAC,
     const u3::irrep& u3BD, const std::vector<u3::gelfand>& gArrBD,
     const u3::irrep& u3ABCD, const std::vector<u3::gelfand>& gArrABCD,
     int rhoABmax, int rhoCDmax, int rhoAB_CDmax, int rhoACmax, int rhoBDmax,
     int rhoAC_BDmax)
  {
#ifdef TIME_U3U9
    static std::chrono::duration<double> u3u9_time(0);
    static double u3u9_last_print = 0.0;
    auto start = std::chrono::high_resolution_clock::now();
#endif

    auto& cgcs = utils::cgcs();
    auto& racahs = utils::racahs();
    auto& wigU3U2db = u3::wigU3U2db();
    auto& u3u6db = u3::u3u6db();
    auto& u3z6db = u3::u3z6db();
/*
    std::vector<double> U(rhoACmax * rhoBDmax * rhoAB_CDmax * rhoABmax *
                              rhoCDmax * rhoAC_BDmax, 0.0);
*/
    U3U9<coeffs_t> U(rhoACmax, rhoBDmax, rhoAB_CDmax, 
                     rhoABmax, rhoCDmax, rhoAC_BDmax);

    // Fast path for any two-zero or single-zero irrep (O(1) 6-irrep calls,
    // zero intermediate-irrep loop, valid for all multiplicities).
    if (detail::try_u3u9_zero(u3A, u3B, u3C, u3D, u3AB, u3CD, u3AC, u3BD,
                              u3ABCD, rhoABmax, rhoCDmax, rhoAB_CDmax,
                              rhoACmax, rhoBDmax, rhoAC_BDmax, U))
    {
      for (size_t i = 0; i < U.size(); ++i)
        if (std::fabs(U[i]) < 1e-14) U[i] = 0.0;
      return U;
    }

    detail::U9Contractor contractor(rhoABmax, rhoCDmax, rhoAB_CDmax,
                                    rhoACmax, rhoBDmax, rhoAC_BDmax);

    // Enumerate intermediate ABC irreps using whichever of the three channels
    // (AB x C, AC x B, ABCD x D*) has the smallest factor dimension.
    const int d1 = std::min(u3AB.dim(), u3C.dim());
    const int d2 = std::min(u3AC.dim(), u3B.dim());
    const int d3 = std::min(u3ABCD.dim(), u3D.dim());

    u3::irreps u3AB_C;
    std::vector<int> mult_cand;
    int cand_mode = 0;
    if (d3 <= d1 && d3 <= d2)
    {
      auto [irr, mult] = u3::decomposition(u3ABCD, u3D.conjugate());
      u3AB_C = std::move(irr);
      mult_cand = std::move(mult);
      cand_mode = 2;
    }
    else if (d2 < d1)
    {
      auto [irr, mult] = u3::decomposition(u3AC, u3B);
      u3AB_C = std::move(irr);
      mult_cand = std::move(mult);
      cand_mode = 1;
    }
    else
    {
      auto [irr, mult] = u3::decomposition(u3AB, u3C);
      u3AB_C = std::move(irr);
      mult_cand = std::move(mult);
      cand_mode = 0;
    }

    for (size_t i = 0; i < u3AB_C.size(); i++)
    {
      const int rhomaxAC_B =
          (cand_mode == 1) ? mult_cand[i] : u3::Rho(u3AC, u3B, u3AB_C[i]);
      if (rhomaxAC_B == 0) continue;

      const int rhomaxAB_C =
          (cand_mode == 0) ? mult_cand[i] : u3::Rho(u3AB, u3C, u3AB_C[i]);
      if (rhomaxAB_C == 0) continue;

      const int rhoABC_Dmax =
          (cand_mode == 2) ? mult_cand[i] : u3::Rho(u3AB_C[i], u3D, u3ABCD);
      if (rhoABC_Dmax == 0) continue;

#if defined(U3LIB_ENABLE_U3U6_CACHE) && defined(U3LIB_ENABLE_U3Z6_CACHE)
      const auto U6_1 = u3u6db.get_U3U6(u3AC, u3B, u3ABCD, u3D,
                                        u3AB_C[i], rhomaxAC_B, rhoABC_Dmax, 
                                        u3BD, rhoBDmax, rhoAC_BDmax);
      if (U6_1.empty()) continue;

      const auto U6_2 = u3u6db.get_U3U6(u3AB, u3C, u3ABCD, u3D,
                                        u3AB_C[i], rhomaxAB_C, rhoABC_Dmax, 
                                        u3CD, rhoCDmax, rhoAB_CDmax);
      if (U6_2.empty()) continue;
    
      const auto Z6 = u3z6db.get_U3Z6(u3B, u3A, u3AB_C[i], u3C, 
                                      u3AB, rhoABmax, rhomaxAB_C, 
                                      u3AC, rhoACmax, rhomaxAC_B);
      if (Z6.empty()) continue;
#else
      u3::gelfands gArrABC = u3::gelfandBasis(u3AB_C[i]);

      const auto U6_1 =
          u3::U6(u3AC, gArrAC, u3B, gArrB, u3ABCD, gArrABCD, u3D, gArrD,
                 u3AB_C[i], gArrABC, rhomaxAC_B, rhoABC_Dmax, u3BD, gArrBD,
                 rhoBDmax, rhoAC_BDmax);

      const auto U6_2 =
          u3::U6(u3AB, gArrAB, u3C, gArrC, u3ABCD, gArrABCD, u3D, gArrD,
                 u3AB_C[i], gArrABC, rhomaxAB_C, rhoABC_Dmax, u3CD, gArrCD,
                 rhoCDmax, rhoAB_CDmax);
      const auto Z6 =
          u3::Z6(u3B, gArrB, u3A, gArrA, u3AB_C[i], gArrABC, u3C, gArrC, u3AB,
                 gArrAB, rhoABmax, rhomaxAB_C, u3AC, gArrAC, rhoACmax,
                 rhomaxAC_B);
#endif

      contractor.accumulate(Z6.data().data(), U6_1.data().data(),
                            U6_2.data().data(), rhomaxAC_B, rhomaxAB_C,
                            rhoABC_Dmax);
    }

    contractor.finalize(U);

    for (int i = 0; i < U.size(); i++)
      if (std::fabs(U[i]) < 1e-14) U[i] = 0.0;

#ifdef TIME_U3U9
    auto end = std::chrono::high_resolution_clock::now();
    u3u9_time += end - start;  // duration in seconds

    // Print occasionally 
    if (u3u9_time.count() - u3u9_last_print >= 10.0) 
    {
        std::cout << "Accumulated U3U9 time: " << u3u9_time.count() << " s\n";
        u3u9_last_print = u3u9_time.count();
    }
#endif

    return U;
  }

  // Database of U9 coefficients
  class U3U9_db
  {
    // using key_type = std::array<uint8_t, 18>;
    using key_type = std::tuple<uint64_t, uint64_t, uint16_t>;
    using value_type = coeffs_t;

#ifdef U3LIB_ENABLE_U3U9_CACHE
    utils::Cache<key_type, value_type> cache_;
    using return_type = std::span<const double>;
#else
    using return_type = std::vector<double>;
#endif

    inline static value_type* p_result_ = nullptr;
#pragma omp threadprivate(p_result_)

  public:
    static void initialize()
    {
      assert(p_result_ == nullptr);
      p_result_ = new value_type;
    }

    static void finalize()
    {
      assert(p_result_ != nullptr);
      delete p_result_;
      p_result_ = nullptr;
    }

    static void initialize_thread()
    {
#ifdef USE_OPENMP
      if (omp_get_thread_num() == 0)
      {
        assert(p_result_ != nullptr);
      }
      else
      {
        assert(p_result_ == nullptr);
        p_result_ = new value_type;
      }
#endif
    }

    static void finalize_thread()
    {
#ifdef USE_OPENMP
      if (omp_get_thread_num() != 0)
      {
        assert(p_result_ != nullptr);
        delete p_result_;
        p_result_ = nullptr;
      }
#endif
    }

  private:
    // This class is a singleton, and cannot be instantiated directly:
    U3U9_db() = default;
    U3U9_db(const U3U9_db&) = delete;
    U3U9_db& operator=(const U3U9_db&) = delete;

    static value_type compute(
      const u3::irrep& u3A, const u3::irrep& u3B,
      const u3::irrep& u3C, const u3::irrep& u3D,
      const u3::irrep& u3AB, const u3::irrep& u3CD,
      const u3::irrep& u3AC, const u3::irrep& u3BD,
      const u3::irrep& u3ABCD, 
      int rhoABmax, int rhoCDmax, int rhoAB_CDmax, 
      int rhoACmax, int rhoBDmax, int rhoAC_BDmax)
    {
#if defined(U3LIB_ENABLE_U3U6_CACHE) && defined(U3LIB_ENABLE_U3Z6_CACHE)
      // When U6/Z6 caches are enabled, U9 fetches cached U6/Z6 tables directly
      // and never reads the Gelfand bases.
      static const std::vector<u3::gelfand> empty_g;
      return U9(u3A, empty_g, u3B, empty_g, u3C, empty_g, u3D, empty_g,
                u3AB, empty_g, u3CD, empty_g, u3AC, empty_g, u3BD, empty_g,
                u3ABCD, empty_g, rhoABmax, rhoCDmax, rhoAB_CDmax, rhoACmax,
                rhoBDmax, rhoAC_BDmax).data();
#else
      std::vector<u3::gelfand> gArrA = u3::gelfandBasis(u3A),
                               gArrB = u3::gelfandBasis(u3B),
                               gArrC = u3::gelfandBasis(u3C),
                               gArrD = u3::gelfandBasis(u3D),
                               gArrAB = u3::gelfandBasis(u3AB),
                               gArrCD = u3::gelfandBasis(u3CD),
                               gArrAC = u3::gelfandBasis(u3AC),
                               gArrBD = u3::gelfandBasis(u3BD),
                               gArrABCD = u3::gelfandBasis(u3ABCD);

      return U9(u3A, gArrA, u3B, gArrB, u3C, gArrC, u3D, gArrD, u3AB, gArrAB,
                u3CD, gArrCD, u3AC, gArrAC, u3BD, gArrBD, u3ABCD, gArrABCD,
                rhoABmax, rhoCDmax, rhoAB_CDmax, rhoACmax, rhoBDmax,
                rhoAC_BDmax).data();
#endif
    }

  public:
    // pass by references to avoid copies
    U3U9<return_type> get_U3U9(
      const u3::irrep& u3A, const u3::irrep& u3B, 
      const u3::irrep& u3C, const u3::irrep& u3D,
      const u3::irrep& u3AB, const u3::irrep& u3CD,
      const u3::irrep& u3AC, const u3::irrep& u3BD, 
      const u3::irrep& u3ABCD,
      int rhoACmax, int rhoBDmax, int rhoABCDmax,
      int rhoABmax, int rhoCDmax, int rhoACBDmax)
    {
      auto coeffs =
          get(u3A, u3B, u3C, u3D, u3AB, u3CD, u3AC, u3BD, u3ABCD, rhoABmax,
              rhoCDmax, rhoABCDmax, rhoACmax, rhoBDmax, rhoACBDmax);

      return {std::move(coeffs),
              static_cast<size_t>(rhoACmax),
              static_cast<size_t>(rhoBDmax),
              static_cast<size_t>(rhoABCDmax),
              static_cast<size_t>(rhoABmax),
              static_cast<size_t>(rhoCDmax),
              static_cast<size_t>(rhoACBDmax)};
    }

    // pass by values to normalize irreps
    return_type get(u3::irrep u3A, u3::irrep u3B, u3::irrep u3C, u3::irrep u3D,
                    u3::irrep u3AB, u3::irrep u3CD, u3::irrep u3AC,
                    u3::irrep u3BD, u3::irrep u3ABCD, int rhoABmax,
                    int rhoCDmax, int rhoABCDmax, int rhoACmax, int rhoBDmax,
                    int rhoACBDmax)
    {
      if ((rhoACmax == 0) || (rhoBDmax == 0) || (rhoABCDmax == 0) ||
          (rhoABmax == 0) || (rhoCDmax == 0) || (rhoACBDmax == 0))
        return {};

      u3A.normalize();
      u3B.normalize();
      u3C.normalize();
      u3D.normalize();
      u3AB.normalize();
      u3CD.normalize();
      u3AC.normalize();
      u3BD.normalize();
      u3ABCD.normalize();

      assert(rhoABmax == Rho(u3A, u3B, u3AB));
      assert(rhoCDmax == Rho(u3C, u3D, u3CD));
      assert(rhoABCDmax == Rho(u3AB, u3CD, u3ABCD));
      assert(rhoACmax == Rho(u3A, u3C, u3AC));
      assert(rhoBDmax == Rho(u3B, u3D, u3BD));
      assert(rhoACBDmax == Rho(u3AC, u3BD, u3ABCD));

      // Bypass cache for O(m) two-zero identity / scalar-interchange cases.
      const bool zA = detail::is_scalar(u3A), zB = detail::is_scalar(u3B),
                 zC = detail::is_scalar(u3C), zD = detail::is_scalar(u3D);
      if ((zB && zD) || (zA && zC) || (zA && zB) || (zC && zD) || (zB && zC) ||
          (zA && zD && rhoABCDmax == 1))
      {
        const size_t total = static_cast<size_t>(rhoACmax) * rhoBDmax *
                             rhoABCDmax * rhoABmax * rhoCDmax * rhoACBDmax;
        p_result_->assign(total, 0.0);
        if (zA && zD)
        {
          (*p_result_)[0] = detail::phi3(u3B, u3C, u3ABCD);
        }
        else
        {
          U3U9<std::span<double>> view(*p_result_, rhoACmax, rhoBDmax,
                                       rhoABCDmax, rhoABmax, rhoCDmax,
                                       rhoACBDmax);
          int mode = (zB && zD) ? 0 : (zA && zC) ? 1 : (zA && zB) ? 2 : (zC && zD) ? 3 : 4;
          if (mode == 0) for (int i = 0; i < rhoACmax; ++i) view(i, 0, i, 0, 0, 0) = 1.0;
          else if (mode == 1) for (int i = 0; i < rhoBDmax; ++i) view(0, i, i, 0, 0, 0) = 1.0;
          else if (mode == 2) for (int i = 0; i < rhoCDmax; ++i) view(0, 0, 0, 0, i, i) = 1.0;
          else if (mode == 3) for (int i = 0; i < rhoABmax; ++i) view(0, 0, 0, i, 0, i) = 1.0;
          else for (int i = 0; i < rhoABCDmax; ++i) view(0, 0, i, 0, 0, i) = 1.0;
        }
        return *p_result_;
      }

#ifdef U3LIB_ENABLE_U3U9_CACHE
      auto make_key = [](const u3::irrep& A, const u3::irrep& B,
                         const u3::irrep& C, const u3::irrep& D,
                         const u3::irrep& AB, const u3::irrep& CD,
                         const u3::irrep& AC, const u3::irrep& BD,
                         const u3::irrep& ABCD) -> key_type
      {
        std::array<utils::UInt8, 18> sk = {
            A.n13(), A.n23(), B.n13(), B.n23(), C.n13(), C.n23(),
            D.n13(), D.n23(), AB.n13(), AB.n23(), CD.n13(), CD.n23(),
            AC.n13(), AC.n23(), BD.n13(), BD.n23(), ABCD.n13(), ABCD.n23()};
        uint64_t k1 =
            (uint64_t(sk[0]) << 56) | (uint64_t(sk[1]) << 48) |
            (uint64_t(sk[2]) << 40) | (uint64_t(sk[3]) << 32) |
            (uint64_t(sk[4]) << 24) | (uint64_t(sk[5]) << 16) |
            (uint64_t(sk[6]) << 8) | uint64_t(sk[7]);
        uint64_t k2 =
            (uint64_t(sk[8]) << 56) | (uint64_t(sk[9]) << 48) |
            (uint64_t(sk[10]) << 40) | (uint64_t(sk[11]) << 32) |
            (uint64_t(sk[12]) << 24) | (uint64_t(sk[13]) << 16) |
            (uint64_t(sk[14]) << 8) | uint64_t(sk[15]);
        uint16_t k3 = (uint16_t(sk[16]) << 8) | uint16_t(sk[17]);
        return {k1, k2, k3};
      };

      const bool any_zero = zA || zB || zC || zD ||
                            detail::is_scalar(u3AB) || detail::is_scalar(u3CD) ||
                            detail::is_scalar(u3AC) || detail::is_scalar(u3BD) ||
                            detail::is_scalar(u3ABCD);

      if (!any_zero)
      {
        // Exact transpose symmetry (B, AB, CD) <-> (C, AC, BD) holds for ALL m
        // and preserves the small-operator / large-ABCD orientation of U9.
        const std::array<uint32_t, 3> cur_side = {
            detail::pack_su3(u3B), detail::pack_su3(u3AB), detail::pack_su3(u3CD)};
        const std::array<uint32_t, 3> tr_side = {
            detail::pack_su3(u3C), detail::pack_su3(u3AC), detail::pack_su3(u3BD)};
        if (tr_side < cur_side)
        {
          const key_type key = make_key(u3A, u3C, u3B, u3D, u3AC, u3BD, u3AB,
                                        u3CD, u3ABCD);
          auto producer = [&u3A, &u3B, &u3C, &u3D, &u3AB, &u3CD, &u3AC, &u3BD,
                           &u3ABCD, rhoABmax, rhoCDmax, rhoABCDmax, rhoACmax,
                           rhoBDmax, rhoACBDmax](key_type)
          {
            return compute(u3A, u3C, u3B, u3D, u3AC, u3BD, u3AB, u3CD, u3ABCD,
                           rhoACmax, rhoBDmax, rhoACBDmax, rhoABmax, rhoCDmax,
                           rhoABCDmax);
          };
          auto accessor = [rhoACmax, rhoBDmax, rhoABCDmax, rhoABmax, rhoCDmax,
                           rhoACBDmax](const auto& element)
          {
            const auto& src = element.second;
            p_result_->resize(src.size());
            const U3U9<std::span<const double>> s(
                src, rhoABmax, rhoCDmax, rhoACBDmax, rhoACmax, rhoBDmax,
                rhoABCDmax);
            U3U9<std::span<double>> dst(
                *p_result_, rhoACmax, rhoBDmax, rhoABCDmax, rhoABmax, rhoCDmax,
                rhoACBDmax);
            for (int d = 0; d < rhoACmax; ++d)
              for (int e = 0; e < rhoBDmax; ++e)
                for (int c = 0; c < rhoABCDmax; ++c)
                  for (int a = 0; a < rhoABmax; ++a)
                    for (int b = 0; b < rhoCDmax; ++b)
                      for (int f = 0; f < rhoACBDmax; ++f)
                        dst(d, e, c, a, b, f) = s(a, b, f, d, e, c);
          };
          cache_.visit(key, producer, accessor);
        }
        else
        {
          const key_type key = make_key(u3A, u3B, u3C, u3D, u3AB, u3CD, u3AC,
                                        u3BD, u3ABCD);
          auto producer = [&u3A, &u3B, &u3C, &u3D, &u3AB, &u3CD, &u3AC, &u3BD,
                           &u3ABCD, rhoABmax, rhoCDmax, rhoABCDmax, rhoACmax,
                           rhoBDmax, rhoACBDmax](key_type)
          {
            return compute(u3A, u3B, u3C, u3D, u3AB, u3CD, u3AC, u3BD, u3ABCD,
                           rhoABmax, rhoCDmax, rhoABCDmax, rhoACmax, rhoBDmax,
                           rhoACBDmax);
          };
          auto accessor = [](const auto& element) { *p_result_ = element.second; };
          cache_.visit(key, producer, accessor);
        }
      }
      else
      {
        const key_type key = make_key(u3A, u3B, u3C, u3D, u3AB, u3CD, u3AC,
                                      u3BD, u3ABCD);
        auto producer = [&u3A, &u3B, &u3C, &u3D, &u3AB, &u3CD, &u3AC, &u3BD,
                         &u3ABCD, rhoABmax, rhoCDmax, rhoABCDmax, rhoACmax,
                         rhoBDmax, rhoACBDmax](key_type)
        {
          return compute(u3A, u3B, u3C, u3D, u3AB, u3CD, u3AC, u3BD, u3ABCD,
                         rhoABmax, rhoCDmax, rhoABCDmax, rhoACmax, rhoBDmax,
                         rhoACBDmax);
        };
        auto accessor = [](const auto& element) { *p_result_ = element.second; };
        cache_.visit(key, producer, accessor);
      }
#else
      *p_result_ = compute(u3A, u3B, u3C, u3D, u3AB, u3CD, u3AC, u3BD, u3ABCD,
                           rhoABmax, rhoCDmax, rhoABCDmax,
                           rhoACmax, rhoBDmax, rhoACBDmax);
#endif

      return *p_result_;
    }

    // TO BE REMOVED IN THE FUTURE:
    value_type get(
      int n13a, int n23a, int n33a, int n13b, int n23b, int n33b, 
      int n13c, int n23c, int n33c, int n13d, int n23d, int n33d,
      int n13ab, int n23ab, int n33ab, int n13cd, int n23cd, int n33cd,
      int n13ac, int n23ac, int n33ac, int n13bd, int n23bd, int n33bd,
      int n13abcd, int n23abcd, int n33abcd)
    {
      u3::irrep u3A(n13a - n33a, n23a - n33a, 0), 
                u3B(n13b - n33b, n23b - n33b, 0), 
                u3C(n13c - n33c, n23c - n33c, 0), 
                u3D(n13d - n33d, n23d - n33d, 0), 
                u3AB(n13ab - n33ab, n23ab - n33ab, 0), 
                u3CD(n13cd - n33cd, n23cd - n33cd, 0), 
                u3AC(n13ac - n33ac, n23ac - n33ac, 0),
                u3BD(n13bd - n33bd, n23bd - n33bd, 0),
                u3ABCD(n13abcd - n33abcd, n23abcd - n33abcd, 0);

      int rhoABmax = Rho(u3A,u3B,u3AB), rhoCDmax = Rho(u3C,u3D,u3CD),
          rhoACmax = Rho(u3A,u3C,u3AC), rhoBDmax = Rho(u3B,u3D,u3BD),
          rhoABCDmax = Rho(u3AB,u3CD,u3ABCD), 
          rhoACBDmax = Rho(u3AC,u3BD,u3ABCD);

      auto res = get(u3A, u3B, u3C, u3D, u3AB, u3CD, u3AC, u3BD, u3ABCD,
                     rhoABmax, rhoCDmax, rhoABCDmax, rhoACmax, rhoBDmax,
                     rhoACBDmax);
      return value_type(res.begin(), res.end());
    }
    
    friend U3U9_db& u3u9db();

#ifdef U3LIB_ENABLE_U3U9_CACHE
    void clear() { cache_.clear(); }
#endif
  };

  inline U3U9_db& u3u9db()
  {
    static U3U9_db u3u9db;

    return u3u9db;
  }

} // namespace u3

#endif

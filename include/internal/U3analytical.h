#ifndef U3LIB_INTERNAL_U3ANALYTICAL_H
#define U3LIB_INTERNAL_U3ANALYTICAL_H

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>

#include "../U3irrep.h"

namespace u3
{
  namespace detail
  {
    // (-1)^p
    inline double sign_pow(int p)
    {
      return ((p & 1) == 0) ? 1.0 : -1.0;
    }

    // check for SU(3)-scalar irrep (0,0), ignoring U(1) shift n33
    inline bool is_scalar(const u3::irrep& r)
    {
      return (r.lam() == 0) && (r.mu() == 0);
    }

    // SU(3) interchange phase for multiplicity-1 coupling X x Y -> Z:
    //   Phi_3(X, Y; Z) = (-1)^(lam_X + mu_X + lam_Y + mu_Y - lam_Z - mu_Z)
    inline double phi3(const u3::irrep& X, const u3::irrep& Y,
                       const u3::irrep& Z)
    {
      return sign_pow(X.lam() + X.mu() + Y.lam() + Y.mu() - Z.lam() - Z.mu());
    }

    // pack a normalized SU(3) irrep into a rank-ordered 32-bit key
    // (smaller lam+mu always sorts before larger, avoiding (0,10) < (1,0))
    inline uint32_t pack_su3(const u3::irrep& r)
    {
      return (static_cast<uint32_t>(r.lam() + r.mu()) << 16) |
             (static_cast<uint32_t>(r.lam()) << 8) |
             static_cast<uint32_t>(r.mu());
    }

    // 48-fold tetrahedral + conjugation symmetry table for multiplicity-1
    // 6-irrep recoupling U6(A, B, ABC, C; AB, BC) (orig indices 0..5).
    //
    // Grouped into 6 blocks of 8 by which original irrep lands in slot 5 (BC),
    // so canonicalization picks the orbit representative that maximizes dim(BC)
    // and dim(ABC) — the two irreps pinned at highest weight in the U6 solver.
    //
    // For each row:
    //   slot[2*k]   = original index (0..5) mapped to output slot k
    //   slot[2*k+1] = 1 if conjugated, 0 otherwise
    //   a_mask      = bitmask over orig[0..5] of (lam+mu)%2 (U3) or (P1+P2)%2 (U4)
    //   b_mask      = bitmask over orig[0..5] of 0 (U3) or (P1+P3)%2 (U4)
    // Then U6(orig) = scale * U6(canon), with
    //   sgn   = (-1)^(popcount((a_bits & a_mask) ^ (b_bits & b_mask)))
    //   scale = sgn * sqrt((dim(AB)*dim(BC)) / (dim(AB')*dim(BC'))).
    struct U6SymRow
    {
      uint8_t slot[12];
      uint8_t a_mask;
      uint8_t b_mask;
    };

    inline constexpr std::array<U6SymRow, 48> kU6SymTable = {{
        // Block 0: slot5 (BC) = orig[0] (A)
        {{1,0, 5,1, 4,0, 2,0, 3,1, 0,0}, 0x39, 0x02},
        {{2,1, 4,0, 5,1, 1,1, 3,1, 0,0}, 0x39, 0x02},
        {{4,1, 2,0, 1,1, 5,1, 3,0, 0,0}, 0x39, 0x02},
        {{5,0, 1,1, 2,0, 4,0, 3,0, 0,0}, 0x39, 0x02},
        {{1,1, 5,0, 4,1, 2,1, 3,0, 0,1}, 0x39, 0x02},
        {{2,0, 4,1, 5,0, 1,0, 3,0, 0,1}, 0x39, 0x02},
        {{4,0, 2,1, 1,0, 5,0, 3,1, 0,1}, 0x39, 0x02},
        {{5,1, 1,0, 2,1, 4,1, 3,1, 0,1}, 0x39, 0x02},
        // Block 1: slot5 (BC) = orig[1] (B)
        {{0,0, 5,0, 4,0, 3,1, 2,0, 1,0}, 0x36, 0x00},
        {{3,0, 4,0, 5,0, 0,1, 2,0, 1,0}, 0x36, 0x00},
        {{4,1, 3,1, 0,1, 5,0, 2,1, 1,0}, 0x36, 0x00},
        {{5,1, 0,1, 3,1, 4,0, 2,1, 1,0}, 0x36, 0x00},
        {{0,1, 5,1, 4,1, 3,0, 2,1, 1,1}, 0x36, 0x00},
        {{3,1, 4,1, 5,1, 0,0, 2,1, 1,1}, 0x36, 0x00},
        {{4,0, 3,0, 0,0, 5,1, 2,0, 1,1}, 0x36, 0x00},
        {{5,0, 0,0, 3,0, 4,1, 2,0, 1,1}, 0x36, 0x00},
        // Block 2: slot5 (BC) = orig[2] (ABC)
        {{0,1, 4,0, 5,0, 3,0, 1,0, 2,0}, 0x36, 0x00},
        {{3,1, 5,0, 4,0, 0,0, 1,0, 2,0}, 0x36, 0x00},
        {{4,1, 0,0, 3,0, 5,0, 1,1, 2,0}, 0x36, 0x00},
        {{5,1, 3,0, 0,0, 4,0, 1,1, 2,0}, 0x36, 0x00},
        {{0,0, 4,1, 5,1, 3,1, 1,1, 2,1}, 0x36, 0x00},
        {{3,0, 5,1, 4,1, 0,1, 1,1, 2,1}, 0x36, 0x00},
        {{4,0, 0,1, 3,1, 5,1, 1,0, 2,1}, 0x36, 0x00},
        {{5,0, 3,1, 0,1, 4,1, 1,0, 2,1}, 0x36, 0x00},
        // Block 3: slot5 (BC) = orig[3] (C)
        {{1,0, 4,1, 5,0, 2,0, 0,1, 3,0}, 0x39, 0x02},
        {{2,1, 5,0, 4,1, 1,1, 0,1, 3,0}, 0x39, 0x02},
        {{4,0, 1,1, 2,0, 5,0, 0,0, 3,0}, 0x39, 0x02},
        {{5,1, 2,0, 1,1, 4,1, 0,0, 3,0}, 0x39, 0x02},
        {{1,1, 4,0, 5,1, 2,1, 0,0, 3,1}, 0x39, 0x02},
        {{2,0, 5,1, 4,0, 1,0, 0,0, 3,1}, 0x39, 0x02},
        {{4,1, 1,0, 2,1, 5,1, 0,1, 3,1}, 0x39, 0x02},
        {{5,0, 2,1, 1,0, 4,0, 0,1, 3,1}, 0x39, 0x02},
        // Block 4: slot5 (BC) = orig[4] (AB)
        {{0,1, 2,0, 1,0, 3,1, 5,0, 4,0}, 0x00, 0x00},
        {{1,1, 3,1, 0,0, 2,0, 5,1, 4,0}, 0x00, 0x00},
        {{2,1, 0,0, 3,1, 1,0, 5,1, 4,0}, 0x00, 0x00},
        {{3,0, 1,0, 2,0, 0,0, 5,0, 4,0}, 0x00, 0x00},
        {{0,0, 2,1, 1,1, 3,0, 5,1, 4,1}, 0x00, 0x00},
        {{1,0, 3,0, 0,1, 2,1, 5,0, 4,1}, 0x00, 0x00},
        {{2,0, 0,1, 3,0, 1,1, 5,0, 4,1}, 0x00, 0x00},
        {{3,1, 1,1, 2,1, 0,1, 5,1, 4,1}, 0x00, 0x00},
        // Block 5: slot5 (BC) = orig[5] (BC)
        {{0,0, 1,0, 2,0, 3,0, 4,0, 5,0}, 0x00, 0x00},
        {{1,1, 0,1, 3,0, 2,0, 4,1, 5,0}, 0x00, 0x00},
        {{2,1, 3,0, 0,1, 1,0, 4,1, 5,0}, 0x00, 0x00},
        {{3,1, 2,0, 1,0, 0,1, 4,0, 5,0}, 0x00, 0x00},
        {{0,1, 1,1, 2,1, 3,1, 4,1, 5,1}, 0x00, 0x00},
        {{1,0, 0,0, 3,1, 2,1, 4,0, 5,1}, 0x00, 0x00},
        {{2,0, 3,1, 0,0, 1,1, 4,0, 5,1}, 0x00, 0x00},
        {{3,0, 2,1, 1,1, 0,0, 4,1, 5,1}, 0x00, 0x00},
    }};

    template <typename Irrep>
    struct U6CanonicalResult
    {
      std::array<Irrep, 6> canon; // {A, B, ABC, C, AB, BC}
      double scale;               // U6(orig) = scale * U6(canon)
    };

    template <typename Irrep, typename PackFn, typename ABitFn, typename BBitFn>
    inline U6CanonicalResult<Irrep>
    canonicalize_u6_48(const std::array<Irrep, 6>& orig, PackFn pack,
                       ABitFn a_bit, BBitFn b_bit)
    {
      using P = decltype(pack(orig[0]));
      std::array<int, 6> dims;
      std::array<Irrep, 6> orig_c;
      std::array<P, 6> kp, kpc;
      int max_d = 0;
      for (int i = 0; i < 6; ++i)
      {
        dims[i] = orig[i].dim();
        if (dims[i] > max_d) max_d = dims[i];
        orig_c[i] = orig[i].conjugate();
        kp[i] = pack(orig[i]);
        kpc[i] = pack(orig_c[i]);
      }

      // Orbit-invariant total order: maximize dim(BC), maximize dim(ABC),
      // then minimize packed (A, B, ABC, C, AB, BC).
      int best_row = -1;
      int best_abc_dim = -1;
      std::array<P, 6> best_key{};

      for (int blk = 0; blk < 6; ++blk)
      {
        if (dims[blk] != max_d) continue;
        for (int off = 0; off < 8; ++off)
        {
          const int r = blk * 8 + off;
          const auto& row = kU6SymTable[r];
          const int abc_d = dims[row.slot[4]];
          if (best_row >= 0 && abc_d < best_abc_dim) continue;
          std::array<P, 6> cand;
          for (int k = 0; k < 6; ++k)
          {
            const uint8_t idx = row.slot[2 * k];
            cand[k] = row.slot[2 * k + 1] ? kpc[idx] : kp[idx];
          }
          if (best_row < 0 || abc_d > best_abc_dim || cand < best_key)
          {
            best_row = r;
            best_abc_dim = abc_d;
            best_key = cand;
          }
        }
      }

      const auto& row = kU6SymTable[best_row];
      std::array<Irrep, 6> canon;
      for (int k = 0; k < 6; ++k)
      {
        const uint8_t idx = row.slot[2 * k];
        canon[k] = row.slot[2 * k + 1] ? orig_c[idx] : orig[idx];
      }

      uint8_t a_bits = 0, b_bits = 0;
      for (int i = 0; i < 6; ++i)
      {
        if (a_bit(orig[i])) a_bits |= static_cast<uint8_t>(1u << i);
        if (b_bit(orig[i])) b_bits |= static_cast<uint8_t>(1u << i);
      }
      const uint8_t masked =
          static_cast<uint8_t>((a_bits & row.a_mask) ^ (b_bits & row.b_mask));
      const double sgn = (std::popcount(masked) & 1) ? -1.0 : 1.0;

      const double dim_orig =
          static_cast<double>(dims[4]) * static_cast<double>(dims[5]);
      const double dim_canon = static_cast<double>(dims[row.slot[8]]) *
                               static_cast<double>(dims[row.slot[10]]);
      const double scale =
          (dim_orig == dim_canon) ? sgn : (sgn * std::sqrt(dim_orig / dim_canon));

      return {canon, scale};
    }

  } // namespace detail
} // namespace u3

#endif

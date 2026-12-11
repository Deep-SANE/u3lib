#ifndef U3LIB_INTERNAL_U3ANALYTICAL_H
#define U3LIB_INTERNAL_U3ANALYTICAL_H

#include <algorithm>
#include <array>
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

    // parity of sum_{all 9} (lam + mu) for U(3) 9-irrep 144-fold symmetry
    inline bool u9_sigma3_odd(const std::array<u3::irrep, 9>& u)
    {
      int s = 0;
      for (const auto& r : u) s += r.lam() + r.mu();
      return (s & 1) != 0;
    }

    // Canonicalization of a multiplicity-1 9-irrep recoupling coefficient
    // under the full 144-fold S_3 x S_3 x Z_2 x Z_2 symmetry group.
    //
    // Arrange the nine irreps in the symmetric 3x3 array
    //   M = [ A    B    AB*  ]
    //       [ C    D    CD*  ]
    //       [ AC*  BD*  ABCD ]
    // where every row and every column couples to the scalar irrep (0,0).
    // Any row permutation pi_r in S_3, column permutation pi_c in S_3,
    // transpose, and global conjugation maps M -> M' with
    //   U9(orig) = scale * U9(canon),
    // where
    //   scale = sgn * sqrt( (dim(AB)*dim(CD)*dim(AC)*dim(BD)) /
    //                       (dim(AB')*dim(CD')*dim(AC')*dim(BD')) ),
    // and sgn = -1 iff (parity(pi_r) ^ parity(pi_c)) is odd and
    //   sum_{all 9} (lam + mu) is odd (for SU(3)), or
    //   sum_{all 9} (P1 + P2)  is odd (for SU(4)).
    //
    // To avoid enumerating all 144 elements, we locate the minimum packed
    // irrep across M and M* (which must land at M'[0][0]) and test only the
    // 8 remaining (row-pair, col-pair, transpose) completions per occurrence.
    template <typename Irrep, typename PackFn, typename SigmaFn>
    struct U9CanonicalResult
    {
      std::array<Irrep, 9> canon; // {A, B, C, D, AB, CD, AC, BD, ABCD}
      double scale;               // U9(orig) = scale * U9(canon)
    };

    template <typename Irrep, typename PackFn, typename SigmaFn>
    inline U9CanonicalResult<Irrep, PackFn, SigmaFn>
    canonicalize_u9_m1(const std::array<Irrep, 9>& orig, PackFn pack,
                       SigmaFn sigma_odd)
    {
      using P = decltype(pack(orig[0]));

      // Build M and M*
      std::array<std::array<Irrep, 3>, 3> M = {
          {{orig[0], orig[1], orig[4].conjugate()},
           {orig[2], orig[3], orig[5].conjugate()},
           {orig[6].conjugate(), orig[7].conjugate(), orig[8]}}};
      std::array<std::array<Irrep, 3>, 3> Mc;
      std::array<std::array<P, 3>, 3> Kp, Kpc;

      P min_k = pack(M[0][0]);
      for (int r = 0; r < 3; ++r)
      {
        for (int c = 0; c < 3; ++c)
        {
          Mc[r][c] = M[r][c].conjugate();
          Kp[r][c] = pack(M[r][c]);
          Kpc[r][c] = pack(Mc[r][c]);
          if (Kp[r][c] < min_k) min_k = Kp[r][c];
          if (Kpc[r][c] < min_k) min_k = Kpc[r][c];
        }
      }

      // 9-tuple comparison key of from_M(M') in slot order
      // (A, B, C, D, AB, CD, AC, BD, ABCD) where slots 4,5,6,7 are conjugated.
      auto eval_key = [](const std::array<std::array<P, 3>, 3>& K,
                         const std::array<std::array<P, 3>, 3>& Kc,
                         const int pr[3], const int pc[3],
                         bool tr) -> std::array<P, 9>
      {
        auto at = [&](int r, int c) -> P
        {
          return tr ? K[pc[c]][pr[r]] : K[pr[r]][pc[c]];
        };
        auto atc = [&](int r, int c) -> P
        {
          return tr ? Kc[pc[c]][pr[r]] : Kc[pr[r]][pc[c]];
        };
        return {at(0, 0),  at(0, 1),  at(1, 0),  at(1, 1), atc(0, 2),
                atc(1, 2), atc(2, 0), atc(2, 1), at(2, 2)};
      };

      bool have_best = false;
      std::array<P, 9> best_key{};
      int best_pr[3] = {0, 1, 2};
      int best_pc[3] = {0, 1, 2};
      bool best_tr = false;
      bool best_cj = false;

      static constexpr int other[3][2] = {{1, 2}, {0, 2}, {0, 1}};

      for (int cj = 0; cj < 2; ++cj)
      {
        const auto& K = cj ? Kpc : Kp;
        const auto& Kc = cj ? Kp : Kpc;
        for (int r0 = 0; r0 < 3; ++r0)
        {
          for (int c0 = 0; c0 < 3; ++c0)
          {
            if (K[r0][c0] != min_k) continue;
            for (int rp = 0; rp < 2; ++rp)
            {
              const int r1 = other[r0][rp];
              const int r2 = other[r0][1 - rp];
              for (int cp = 0; cp < 2; ++cp)
              {
                const int c1 = other[c0][cp];
                const int c2 = other[c0][1 - cp];
                // tr = false: pr = {r0, r1, r2}, pc = {c0, c1, c2}
                {
                  const int pr[3] = {r0, r1, r2};
                  const int pc[3] = {c0, c1, c2};
                  auto k = eval_key(K, Kc, pr, pc, false);
                  if (!have_best || k < best_key)
                  {
                    have_best = true;
                    best_key = k;
                    best_pr[0] = pr[0]; best_pr[1] = pr[1]; best_pr[2] = pr[2];
                    best_pc[0] = pc[0]; best_pc[1] = pc[1]; best_pc[2] = pc[2];
                    best_tr = false;
                    best_cj = (cj != 0);
                  }
                }
                // tr = true: M'[r][c] = M_cj[pc[c]][pr[r]], so (r0,c0) maps to
                // (0,0) when pc[0] = r0 and pr[0] = c0.
                {
                  const int pr[3] = {c0, c1, c2};
                  const int pc[3] = {r0, r1, r2};
                  auto k = eval_key(K, Kc, pr, pc, true);
                  if (!have_best || k < best_key)
                  {
                    have_best = true;
                    best_key = k;
                    best_pr[0] = pr[0]; best_pr[1] = pr[1]; best_pr[2] = pr[2];
                    best_pc[0] = pc[0]; best_pc[1] = pc[1]; best_pc[2] = pc[2];
                    best_tr = true;
                    best_cj = (cj != 0);
                  }
                }
              }
            }
          }
        }
      }

      const auto& S = best_cj ? Mc : M;
      const auto& Sc = best_cj ? M : Mc;
      auto at = [&](int r, int c) -> Irrep
      {
        return best_tr ? S[best_pc[c]][best_pr[r]] : S[best_pr[r]][best_pc[c]];
      };
      auto atc = [&](int r, int c) -> Irrep
      {
        return best_tr ? Sc[best_pc[c]][best_pr[r]]
                       : Sc[best_pr[r]][best_pc[c]];
      };

      std::array<Irrep, 9> canon = {
          at(0, 0),  at(0, 1),  at(1, 0),  at(1, 1), atc(0, 2),
          atc(1, 2), atc(2, 0), atc(2, 1), at(2, 2)};

      auto perm_parity = [](const int p[3]) -> int
      {
        return ((p[0] > p[1]) + (p[0] > p[2]) + (p[1] > p[2])) & 1;
      };
      const int par = perm_parity(best_pr) ^ perm_parity(best_pc);
      const double sgn = (par && sigma_odd(orig)) ? -1.0 : 1.0;

      // U9(canon) = sgn * sqrt(dim_canon / dim_orig) * U9(orig)
      // => U9(orig) = sgn * sqrt(dim_orig / dim_canon) * U9(canon)
      const double dim_orig = static_cast<double>(orig[4].dim()) *
                              static_cast<double>(orig[5].dim()) *
                              static_cast<double>(orig[6].dim()) *
                              static_cast<double>(orig[7].dim());
      const double dim_canon = static_cast<double>(canon[4].dim()) *
                               static_cast<double>(canon[5].dim()) *
                               static_cast<double>(canon[6].dim()) *
                               static_cast<double>(canon[7].dim());
      const double scale =
          (dim_orig == dim_canon) ? sgn : (sgn * std::sqrt(dim_orig / dim_canon));

      return {canon, scale};
    }

  } // namespace detail
} // namespace u3

#endif

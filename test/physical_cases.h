#pragma once
#include <U3generatorsRME.h>
#include "test_helpers.h"
namespace test
{
  inline void physical(Suite& suite, Reference& ref)
  {
    for (const auto& x : couplings())
      suite.run(
          "Physical coefficients " + label(x) +
              " against documented values and orthogonality",
          [&]
          {
            auto pa = u3::physicalBasis(x.a), pb = u3::physicalBasis(x.b),
                 pc = u3::physicalBasis(x.c);
            int rho = u3::Rho(x.a, x.b, x.c);
            auto [indices, coeffs] = u3::WigU3SO3(rho, pa, pb, pc);
            require(!coeffs.empty(), "Empty physical coefficient block");
            // Independent contraction for one complete kappa/rho block at
            // M_C=0. This exercises a different magnetic projection from the
            // library's highest-M reduced-coefficient construction.
            {
              auto [ai, bi, ci] = indices[indices.size() / 2];
              int LA = pa[ai].L(), LB = pb[bi].L(), LC = pc[ci].L(), MA = 0;
              double angular = 0;
              for (int m = -std::min(LA, LB); m <= std::min(LA, LB); ++m)
              {
                double candidate = utils::cgcs().get(
                    {2 * LA, 2 * LB, 2 * LC, 2 * m, -2 * m, 0});
                if (std::abs(candidate) > std::abs(angular))
                {
                  angular = candidate;
                  MA = m;
                }
              }
              require(std::abs(angular) > 1e-12,
                      "Nonzero angular CG for contraction");
              auto ga = u3::gelfandBasis(x.a), gb = u3::gelfandBasis(x.b),
                   gc = u3::gelfandBasis(x.c);
              auto [ia, ta] = u3::phys_to_cano(pa[ai], MA, ga);
              auto [ib, tb] = u3::phys_to_cano(pb[bi], -MA, gb);
              auto [ic, tc] = u3::phys_to_cano(pc[ci], 0, gc);
              auto canonical = u3::WigU3U2(x.a, x.b, x.c, rho, -1, ga, gb, gc);
              auto actual = coeffs[indices.size() / 2];
              std::vector<double> contracted(actual.size(), 0);
              // Explicit product-basis sum, with full canonical SU(2) CG
              // factors.
              for (int c = 0; c < int(ic.size()); ++c)
              {
                auto g = gc[ic[c]];
                auto allowed = u3::expand_to_uncoupled(g, ga, gb);
                for (auto [aidx, bidx] : allowed)
                {
                  auto ita = std::find(ia.begin(), ia.end(), aidx),
                       itb = std::find(ib.begin(), ib.end(), bidx);
                  if (ita == ia.end() || itb == ib.end())
                    continue;
                  int a = std::distance(ia.begin(), ita),
                      b = std::distance(ib.begin(), itb);
                  auto ag = ga[aidx], bg = gb[bidx];
                  auto acc = canonical.find_row(ag.n12(), ag.n22(), bg.n12(),
                                                bg.n22(), g.n12(), g.n22());
                  if (!acc.allowed)
                    continue;
                  double cg = utils::cgcs().get(
                      {ag.Lambdax2(), bg.Lambdax2(), g.Lambdax2(),
                       ag.MLambdax2(), bg.MLambdax2(), g.MLambdax2()});
                  for (int ka = 0; ka < ta.cols(); ++ka)
                    for (int kb = 0; kb < tb.cols(); ++kb)
                      for (int kc = 0; kc < tc.cols(); ++kc)
                        for (int r = 0; r < rho; ++r)
                        {
                          int index =
                              ((ka * tb.cols() + kb) * tc.cols() + kc) * rho +
                              r;
                          contracted[index] += ta(a, ka) * tb(b, kb) *
                                               tc(c, kc) * cg *
                                               canonical.get(acc, r);
                        }
                }
              }
              for (int i = 0; i < int(actual.size()); ++i)
                near(contracted[i], angular * actual[i],
                     "Independent physical/canonical contraction", 1e-10,
                     1e-10);
            }
            for (int z = 0; z < int(pc.size()); ++z)
            {
              int nk = pc[z].kappa();
              Eigen::MatrixXd gram = Eigen::MatrixXd::Zero(nk * rho, nk * rho);
              for (int t = 0; t < int(indices.size()); ++t)
              {
                auto [a, b, c] = indices[t];
                if (c != z)
                  continue;
                const auto& v = coeffs[t];
                for (int ka = 0; ka < pa[a].kappa(); ++ka)
                  for (int kb = 0; kb < pb[b].kappa(); ++kb)
                  {
                    Eigen::VectorXd row(nk * rho);
                    for (int kc = 0; kc < nk; ++kc)
                      for (int r = 0; r < rho; ++r)
                      {
                        double value = v(ka, kb, kc, r);
                        row[kc * rho + r] = value;
                        ref.check(key(label(x), pa[a].L(), pb[b].L(), pc[c].L(),
                                      ka, kb, kc, r),
                                  value);
                        if (x.a.lam() == 0 && x.a.mu() == 0)
                          near(value, kb == kc ? 1 : 0,
                               "Analytic scalar physical coefficient");
                      }
                    gram += row * row.transpose();
                  }
              }
              near(
                  (gram - Eigen::MatrixXd::Identity(nk * rho, nk * rho)).norm(),
                  0, "Physical reduced-CG orthogonality", 1e-9, 0);
            }
          });

    suite.run(
        "Physical generator RMEs (L, Q) zero-based multiplicity reporting",
        [&]
        {
          u3::physicalvector p22_2(u3::irrep(2, 2), 2);
          require(p22_2.kappa() == 2, "kappa(2,2; L=2) == 2");
          std::vector<int> bk_L, kk_L;
          auto rme_L = u3::RME_L(p22_2, p22_2, bk_L, kk_L);
          require(bk_L.size() == 2 && kk_L.size() == 2, "RME_L out-param size");
          require(bk_L[0] == 0 && bk_L[1] == 1, "RME_L bra_kappa zero-based");
          require(kk_L[0] == 0 && kk_L[1] == 1, "RME_L ket_kappa zero-based");
          require(rme_L.rows() == 2 && rme_L.cols() == 2, "RME_L shape");
          const double expected_L = std::sqrt(2.0 * 3.0 * 5.0);
          near(rme_L(0, 0), expected_L, "RME_L diagonal (0,0)");
          near(rme_L(1, 1), expected_L, "RME_L diagonal (1,1)");
          near(rme_L(0, 1), 0.0, "RME_L off-diagonal (0,1) must vanish");
          near(rme_L(1, 0), 0.0, "RME_L off-diagonal (1,0) must vanish");

          // Verify 1-row (lam, 0) and dual (0, mu) RME_Q closed forms (m=0,+2,-2)
          for (int N : {2, 4, 5})
          {
            for (bool is_lam0 : {true, false})
            {
              u3::irrep ir = is_lam0 ? u3::irrep(N, 0) : u3::irrep(0, N);
              auto pb = u3::physicalBasis(ir);
              for (auto p : pb)
              {
                const double L = static_cast<double>(p.L());
                std::vector<int> b0, k0;
                auto q0 = u3::RME_Q(p, p, b0, k0);
                double exp0 =
                    (p.L() == 0)
                        ? 0.0
                        : (is_lam0 ? 1.0 : -1.0) * (2.0 * N + 3.0) *
                              std::sqrt(L * (L + 1.0) * (2.0 * L + 1.0) /
                                        (6.0 * (2.0 * L - 1.0) *
                                         (2.0 * L + 3.0)));
                near(q0(0, 0), exp0, "RME_Q 1-row m=0");
                if (p.L() + 2 <= N)
                {
                  u3::physicalvector p2(ir, p.L() + 2);
                  std::vector<int> bp, kp, bm, km;
                  auto qp = u3::RME_Q(p2, p, bp, kp);
                  auto qm = u3::RME_Q(p, p2, bm, km);
                  double exp2 =
                      (is_lam0 ? -1.0 : 1.0) *
                      std::sqrt(((L + 1.0) * (L + 2.0) / (2.0 * L + 3.0)) *
                                (N - L) * (N + L + 3.0));
                  near(qp(0, 0), exp2, "RME_Q 1-row m=+2");
                  near(qm(0, 0), exp2, "RME_Q 1-row m=-2");
                }
              }
            }
          }

          std::vector<int> bk_Q, kk_Q;
          auto rme_Q = u3::RME_Q(p22_2, p22_2, bk_Q, kk_Q);
          require(bk_Q.size() == 2 && kk_Q.size() == 2, "RME_Q out-param size");
          require(bk_Q[0] == 0 && bk_Q[1] == 1, "RME_Q bra_kappa zero-based");
          require(kk_Q[0] == 0 && kk_Q[1] == 1, "RME_Q ket_kappa zero-based");
          require(rme_Q.rows() == 2 && rme_Q.cols() == 2, "RME_Q shape");

          // Off-diagonal L branch for Q (m = -2)
          u3::physicalvector p22_0(u3::irrep(2, 2), 0);
          std::vector<int> bk_Q02, kk_Q02;
          auto rme_Q02 = u3::RME_Q(p22_0, p22_2, bk_Q02, kk_Q02);
          require(bk_Q02.size() == 1 && kk_Q02.size() == 2, "RME_Q m=-2 size");
          require(bk_Q02[0] == 0, "RME_Q m=-2 bra_kappa zero-based");
          require(kk_Q02[0] == 0 && kk_Q02[1] == 1, "RME_Q m=-2 ket_kappa zero-based");

          // L = 0 diagonal and L' = 1, L = 0 must vanish (no NaN)
          std::vector<int> bk_Q00, kk_Q00;
          auto rme_Q00 = u3::RME_Q(p22_0, p22_0, bk_Q00, kk_Q00);
          require(rme_Q00.allFinite(), "RME_Q (2,2) L=0 finite");
          near(rme_Q00(0, 0), 0.0, "RME_Q (2,2) L=0 vanishes");
          u3::physicalvector p21_1(u3::irrep(2, 1), 1);
          u3::physicalvector p21_2(u3::irrep(2, 1), 2);
          std::vector<int> bk_diff, kk_diff;
          auto rme_Ldiff = u3::RME_L(p22_2, p21_2, bk_diff, kk_diff);
          near(rme_Ldiff.norm(), 0.0, "RME_L vanishes across different irreps");

          // Unnormalized n33 != 0 invariance for phys_to_cano and RME_Q
          u3::irrep ir_norm(2, 1);
          u3::irrep ir_shift(4, 2, 1); // same (2,1) with n33 = 1
          u3::physicalvector p_norm(ir_norm, 2);
          u3::physicalvector p_shift(ir_shift, 2);
          std::vector<int> bn, kn, bs, ks;
          auto q_norm = u3::RME_Q(p_norm, p_norm, bn, kn);
          auto q_shift = u3::RME_Q(p_shift, p_shift, bs, ks);
          near((q_norm - q_shift).norm(), 0.0,
               "RME_Q invariant under n33 shift", 1e-11, 0.0);
          auto g_norm = u3::gelfandBasis(ir_norm);
          auto g_shift = u3::gelfandBasis(ir_shift);
          auto [cn, Tn] = u3::phys_to_cano(p_norm, -1, g_norm);
          auto [cs, Ts] = u3::phys_to_cano(p_shift, -1, g_shift);
          require(cn.size() == cs.size(), "phys_to_cano M<0 size matches n33 shift");
          near((Tn - Ts).norm(), 0.0,
               "phys_to_cano M<0 invariant under n33 shift", 1e-11, 0.0);

          // su3::kmax bounds check
          require(su3::kmax(2, 0, 3) == 0, "kmax returns 0 for L > lam+mu");
          require(su3::kmax(2, 0, -1) == 0, "kmax returns 0 for L < 0");
        });

    suite.run("Phase 4: phys_to_cano recurrences and WigU3SO3 scalar/symmetry fast paths",
              [&]
              {
                // Verify (0, mu) and (lam, 0) 2-term recurrence matches Lprojection nullspace.
                for (int mu = 0; mu <= 8; ++mu)
                {
                  u3::irrep ir(0, mu);
                  auto gArr = u3::gelfandBasis(ir);
                  for (auto p : u3::physicalBasis(ir))
                  {
                    auto [c, T] = u3::phys_to_cano(p, p.L(), gArr);
                    auto Lproj = u3::Lprojection(gArr, c);
                    auto T_ref = utils::null_space(Lproj);
                    require(T.rows() == T_ref.rows() && T.cols() == T_ref.cols(),
                            "U3 single-row phys_to_cano shape");
                    near((T - T_ref).norm(), 0.0,
                         "U3 single-row phys_to_cano vs QR", 1e-11, 0.0);
                  }
                }
                // Compare WigU3SO3_db (scalar + safe S3xZ2 symmetries) against
                // direct u3::WigU3SO3 across non-sc, mixed-sc, and unsafe sc cases.
                std::vector<std::tuple<u3::irrep, u3::irrep, u3::irrep>> triples = {
                    {{0, 0}, {3, 1}, {3, 1}},
                    {{3, 1}, {0, 0}, {3, 1}},
                    {{3, 1}, {1, 3}, {0, 0}}, // output scalar non-sc (kappa > 1)
                    {{4, 4}, {4, 4}, {0, 0}}, // output scalar sc (incl. kappa=2 unsafe!)
                    {{2, 1}, {2, 0}, {2, 2}}, // mixed sc (C self-conj)
                    {{2, 2}, {2, 0}, {3, 1}}, // mixed sc (A self-conj)
                    {{3, 1}, {2, 0}, {3, 2}}, // all non-sc (full 12-fold)
                };
                for (const auto& [A, B, C] : triples)
                {
                  int rho = u3::Rho(A, B, C);
                  auto pa = u3::physicalBasis(A), pb = u3::physicalBasis(B),
                       pc = u3::physicalBasis(C);
                  auto [idxs, ref_blocks] = u3::WigU3SO3(rho, pa, pb, pc);
                  for (size_t t = 0; t < idxs.size(); ++t)
                  {
                    auto [ai, bi, ci] = idxs[t];
                    auto db_v = u3::wigU3SO3db().get_U3SO3(
                        A.lam(), A.mu(), pa[ai].L(), B.lam(), B.mu(),
                        pb[bi].L(), C.lam(), C.mu(), pc[ci].L());
                    require(db_v.size() == ref_blocks[t].size(),
                            "WigU3SO3 db vs direct size");
                    for (size_t k = 0; k < db_v.size(); ++k)
                      near(db_v[k], ref_blocks[t][k],
                           "WigU3SO3 db vs direct value", 1e-10, 1e-10);
                  }
                }
              });

    suite.run("WigU3SO3 zero-copy SharedCoeffs: simultaneous live handles and clear() safety",
              [&]
              {
                // Non-const handles test C++20 requires constraints on U3SO3<SharedCoeffs>.
                auto w1 = u3::wigU3SO3db().get_U3SO3(2, 2, 2, 2, 2, 2, 2, 2, 2);
                require(w1.size() == 24 && !w1.empty(), "WigU3SO3 handle w1 size");
                const double* ptr1 = w1.data().data();
                std::span<const double> sp1 = w1.data();
                require(sp1.size() == 24 && sp1.data() == ptr1,
                        "WigU3SO3 SharedCoeffs implicit std::span");
                std::vector<double> vec1 = u3::wigU3SO3db().get(2, 2, 2, 2, 2, 2, 2, 2, 2);
                require(vec1.size() == 24, "WigU3SO3 SharedCoeffs implicit std::vector");
                u3::U3SO3<u3::coeffs_t> owned1 = w1;
                require(owned1.size() == 24, "U3SO3<SharedCoeffs> -> U3SO3<coeffs_t>");

                // Fetch distinct cached, remapped, and analytic blocks while w1 stays live.
                auto w2 = u3::wigU3SO3db().get_U3SO3(1, 1, 1, 1, 1, 1, 1, 1, 2);
                auto w3 = u3::wigU3SO3db().get_U3SO3(3, 1, 2, 2, 0, 2, 3, 2, 2);
                auto w4 = u3::wigU3SO3db().get_U3SO3(0, 0, 0, 3, 1, 2, 3, 1, 2);
                std::vector<double> snap2(w2.data().begin(), w2.data().end());
                std::vector<double> snap3(w3.data().begin(), w3.data().end());
                std::vector<double> snap4(w4.data().begin(), w4.data().end());

                for (size_t i = 0; i < vec1.size(); ++i)
                {
                  near(w1[i], vec1[i], "w1 intact after subsequent WigU3SO3 lookups");
                  near(owned1[i], vec1[i], "owned1 matches w1");
                }
                near(w1(1, 0, 1, 2), owned1(1, 0, 1, 2),
                     "non-const w1(...) matches owned1");
#ifdef U3LIB_ENABLE_WIGU3SO3_CACHE
                auto w1_hit = u3::wigU3SO3db().get_U3SO3(2, 2, 2, 2, 2, 2, 2, 2, 2);
                require(w1_hit.data().data() == ptr1,
                        "WigU3SO3 cache hit returns zero-copy shared buffer");
#endif
                // Clear cache and verify all live handles remain intact.
                u3::wigU3SO3db().clear();
                for (size_t i = 0; i < vec1.size(); ++i)
                  near(w1[i], vec1[i], "w1 survives wigU3SO3db().clear()");
                for (size_t i = 0; i < snap2.size(); ++i)
                  near(w2[i], snap2[i], "w2 survives wigU3SO3db().clear()");
                for (size_t i = 0; i < snap3.size(); ++i)
                  near(w3[i], snap3[i], "w3 survives wigU3SO3db().clear()");
                for (size_t i = 0; i < snap4.size(); ++i)
                  near(w4[i], snap4[i], "w4 survives wigU3SO3db().clear()");
              });
  }
} // namespace test

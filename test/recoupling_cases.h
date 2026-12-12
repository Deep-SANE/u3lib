#pragma once
#include "test_helpers.h"
namespace test
{
  struct TripleChannel
  {
    u3::irrep intermediate;
    int pair_rho, total_rho;
  };

  // Complete multiplicity-resolved basis for (A x B) x C -> total.
  inline auto triple_channels(const u3::irrep& a, const u3::irrep& b,
                              const u3::irrep& c, const u3::irrep& total)
  {
    std::vector<TripleChannel> channels;
    auto [irreps, multiplicities] = u3::decomposition(a, b);
    for (int i = 0; i < int(irreps.size()); ++i)
      for (int r = 0; r < multiplicities[i]; ++r)
        for (int t = 0; t < u3::Rho(irreps[i], c, total); ++t)
        {
          require(irreps[i].lam() <= 5 && irreps[i].mu() <= 5,
                  "Intermediate irrep exceeds test bound");
          channels.push_back({irreps[i], r, t});
        }
    return channels;
  }

  inline void multiplicity_u6z6(Suite& suite, Reference& ref, u3::irrep a,
                                u3::irrep b, u3::irrep c, u3::irrep total,
                                int expected_dimension,
                                bool expect_total_multiplicity = true)
  {
    auto left = triple_channels(a, b, c, total);
    // U6 uses A x (B x C); multiplicity counts agree with (B x C) x A,
    // but coefficient retrieval below preserves the actual coupling order.
    auto rightU = triple_channels(b, c, a, total);
    auto rightZ = triple_channels(a, c, b, total);
    for (bool isZ : {false, true})
    {
      std::string kind = isZ ? "Z6" : "U6";
      suite.run(
          kind + " " + irname(a) + "x" + irname(b) + "x" + irname(c) + " -> " +
              irname(total) +
              ": complete multiplicity matrix against documented values and "
              "orthogonality",
          [&]
          {
            const auto& right = isZ ? rightZ : rightU;
            require(left.size() == size_t(expected_dimension) &&
                        right.size() == left.size(),
                    "Complete recoupling basis dimension");
            Eigen::MatrixXd matrix(left.size(), right.size());
            bool pair_multiplicity = false, total_multiplicity = false;
            for (int i = 0; i < int(left.size()); ++i)
              for (int j = 0; j < int(right.size()); ++j)
              {
                const auto& l = left[i];
                const auto& r = right[j];
                int rAB = u3::Rho(a, b, l.intermediate),
                    rAB_C = u3::Rho(l.intermediate, c, total);
                int rPair = isZ ? u3::Rho(a, c, r.intermediate)
                                : u3::Rho(b, c, r.intermediate);
                int rTotal = isZ ? u3::Rho(r.intermediate, b, total)
                                 : u3::Rho(a, r.intermediate, total);
                pair_multiplicity |= rAB > 1 || rPair > 1;
                total_multiplicity |= rAB_C > 1 || rTotal > 1;
                double value;
                if (isZ)
                {
                  const auto block = u3::u3z6db().get_U3Z6(
                      b, a, total, c, l.intermediate, rAB, rAB_C,
                      r.intermediate, rPair, rTotal);
                  require(block.size() == size_t(rAB * rAB_C * rPair * rTotal),
                          "Z6 block dimensions");
                  value =
                      block(l.pair_rho, l.total_rho, r.pair_rho, r.total_rho);
                }
                else
                {
                  const auto block = u3::u3u6db().get_U3U6(
                      a, b, total, c, l.intermediate, rAB, rAB_C,
                      r.intermediate, rPair, rTotal);
                  require(block.size() == size_t(rAB * rAB_C * rPair * rTotal),
                          "U6 block dimensions");
                  value =
                      block(l.pair_rho, l.total_rho, r.pair_rho, r.total_rho);
                }
                matrix(i, j) = value;
                ref.check(key(kind + "multi", irname(a), irname(b), irname(c),
                              irname(total), irname(l.intermediate), l.pair_rho,
                              l.total_rho, irname(r.intermediate), r.pair_rho,
                              r.total_rho),
                          value);
              }
            if (expect_total_multiplicity)
              require(total_multiplicity,
                      "Expected nontrivial final coupling multiplicity");
            else
              require(pair_multiplicity,
                      "Expected nontrivial pair multiplicity");
            if (a == b && b == c)
              require(pair_multiplicity,
                      "Expected nontrivial pair multiplicity");
            orthogonal(matrix, kind + " complete column orthogonality");
            orthogonal(matrix.transpose(),
                       kind + " complete row orthogonality");
          });
    }
  }

  struct FourChannel
  {
    u3::irrep first, second;
    int first_rho, second_rho, total_rho;
  };
  inline auto four_channels(const u3::irrep& a, const u3::irrep& b,
                            const u3::irrep& c, const u3::irrep& d,
                            const u3::irrep& total)
  {
    std::vector<FourChannel> channels;
    auto [ab, rab] = u3::decomposition(a, b);
    auto [cd, rcd] = u3::decomposition(c, d);
    for (int i = 0; i < int(ab.size()); ++i)
      for (int j = 0; j < int(cd.size()); ++j)
        for (int p = 0; p < rab[i]; ++p)
          for (int q = 0; q < rcd[j]; ++q)
            for (int r = 0; r < u3::Rho(ab[i], cd[j], total); ++r)
            {
              require(ab[i].lam() <= 5 && ab[i].mu() <= 5 && cd[j].lam() <= 5 &&
                          cd[j].mu() <= 5,
                      "Intermediate irrep exceeds test bound");
              channels.push_back({ab[i], cd[j], p, q, r});
            }
    return channels;
  }

  inline void multiplicity_u9(Suite& suite, Reference& ref, u3::irrep total,
                              int expected_dimension)
  {
    u3::irrep f(1, 1);
    suite.run(
        "U9 four (1,1) irreps -> " + irname(total) +
            ": complete multiplicity matrix against documented values and "
            "orthogonality",
        [&]
        {
          auto channels = four_channels(f, f, f, f, total);
          require(channels.size() == size_t(expected_dimension),
                  "Complete U9 basis dimension");
          Eigen::MatrixXd matrix(channels.size(), channels.size());
          bool pair_multiplicity = false, total_multiplicity = false;
          for (int i = 0; i < int(channels.size()); ++i)
            for (int j = 0; j < int(channels.size()); ++j)
            {
              const auto& l = channels[i];
              const auto& r = channels[j];
              int rab = u3::Rho(f, f, l.first), rcd = u3::Rho(f, f, l.second),
                  rl = u3::Rho(l.first, l.second, total);
              int rac = u3::Rho(f, f, r.first), rbd = u3::Rho(f, f, r.second),
                  rr = u3::Rho(r.first, r.second, total);
              pair_multiplicity |= rab > 1 && rcd > 1 && rac > 1 && rbd > 1;
              total_multiplicity |= rl > 1 && rr > 1;
              const auto block = u3::u3u9db().get_U3U9(
                  f, f, f, f, l.first, l.second, r.first, r.second, total, rac,
                  rbd, rl, rab, rcd, rr);
              require(block.size() == size_t(rab * rcd * rl * rac * rbd * rr),
                      "U9 block dimensions");
              // The structured API's axis order is AC, BD, (AB CD), AB, CD, (AC
              // BD).
              double value = block(r.first_rho, r.second_rho, l.total_rho,
                                   l.first_rho, l.second_rho, r.total_rho);
              matrix(i, j) = value;
              ref.check(key("U9multi", irname(f), irname(total),
                            irname(l.first), irname(l.second), l.first_rho,
                            l.second_rho, l.total_rho, irname(r.first),
                            irname(r.second), r.first_rho, r.second_rho,
                            r.total_rho),
                        value);
            }
          require(pair_multiplicity,
                  "Expected multiplicity on all four pair-coupling axes");
          if (total == f)
            require(total_multiplicity,
                    "Expected multiplicity on both final-coupling axes");
          orthogonal(matrix, "U9 complete column orthogonality");
          orthogonal(matrix.transpose(), "U9 complete row orthogonality");
        });
  }

  inline void multiplicity_u9_general(Suite& suite, Reference& ref, u3::irrep a,
                                      u3::irrep b, u3::irrep c, u3::irrep d,
                                      u3::irrep total, int expected_dimension)
  {
    suite.run(
        "U9 " + irname(a) + "x" + irname(b) + "x" + irname(c) + "x" +
            irname(d) + " -> " + irname(total) +
            ": complete multiplicity matrix against documented values and "
            "orthogonality",
        [&]
        {
          auto left = four_channels(a, b, c, d, total);
          auto right = four_channels(a, c, b, d, total);
          require(left.size() == size_t(expected_dimension) &&
                      right.size() == left.size(),
                  "Complete U9 basis dimension");
          Eigen::MatrixXd matrix(left.size(), right.size());
          bool pair_multiplicity = false;
          for (int i = 0; i < int(left.size()); ++i)
            for (int j = 0; j < int(right.size()); ++j)
            {
              const auto& l = left[i];
              const auto& r = right[j];
              int rab = u3::Rho(a, b, l.first), rcd = u3::Rho(c, d, l.second),
                  rl = u3::Rho(l.first, l.second, total);
              int rac = u3::Rho(a, c, r.first), rbd = u3::Rho(b, d, r.second),
                  rr = u3::Rho(r.first, r.second, total);
              pair_multiplicity |= rab > 1 || rcd > 1 || rac > 1 || rbd > 1;
              const auto block = u3::u3u9db().get_U3U9(
                  a, b, c, d, l.first, l.second, r.first, r.second, total, rac,
                  rbd, rl, rab, rcd, rr);
              require(block.size() == size_t(rab * rcd * rl * rac * rbd * rr),
                      "U9 block dimensions");
              // The structured API's axis order is AC, BD, (AB CD), AB, CD, (AC
              // BD).
              double value = block(r.first_rho, r.second_rho, l.total_rho,
                                   l.first_rho, l.second_rho, r.total_rho);
              matrix(i, j) = value;
              ref.check(key("U9multi4", irname(a), irname(b), irname(c),
                            irname(d), irname(total), irname(l.first),
                            irname(l.second), l.first_rho, l.second_rho,
                            l.total_rho, irname(r.first), irname(r.second),
                            r.first_rho, r.second_rho, r.total_rho),
                        value);
            }
          require(pair_multiplicity, "Expected nontrivial pair multiplicity");
          orthogonal(matrix, "U9 complete column orthogonality");
          orthogonal(matrix.transpose(), "U9 complete row orthogonality");
        });
  }

  inline void recoupling(Suite& suite, Reference& ref)
  {
    // Full 2x2 recoupling matrices for three fundamentals with total (1,1).
    // Keep these small analytic anchors alongside the multiplicity cases below.
    for (bool scalar : {true, false})
      suite.run(std::string("U6/Z6 ") +
                    (scalar ? "scalar identity"
                            : "three fundamentals, complete channel matrices") +
                    " against documented values",
                [&]
                {
                  u3::irrep f = scalar ? u3::irrep(0, 0) : u3::irrep(1, 0);
                  u3::irrep total = scalar ? u3::irrep(0, 0) : u3::irrep(1, 1);
                  std::vector<u3::irrep> channels =
                      scalar ? std::vector<u3::irrep>{{0, 0}}
                             : std::vector<u3::irrep>{{2, 0}, {0, 1}};
                  Eigen::MatrixXd U(channels.size(), channels.size()), Z = U;
                  for (int i = 0; i < int(channels.size()); ++i)
                    for (int j = 0; j < int(channels.size()); ++j)
                    {
                      auto u = u3::u3u6db().get(f, f, total, f, channels[i], 1,
                                                1, channels[j], 1, 1);
                      auto z = u3::u3z6db().get(f, f, total, f, channels[i], 1,
                                                1, channels[j], 1, 1);
                      require(u.size() == 1 && z.size() == 1,
                              "Recoupling block dimension");
                      U(i, j) = u[0];
                      Z(i, j) = z[0];
                      ref.check(key("U6", irname(f), irname(total),
                                    irname(channels[i]), irname(channels[j])),
                                u[0]);
                      ref.check(key("Z6", irname(f), irname(total),
                                    irname(channels[i]), irname(channels[j])),
                                z[0]);
                      if (scalar)
                      {
                        near(u[0], 1, "Scalar U6");
                        near(z[0], 1, "Scalar Z6");
                      }
                    }
                  orthogonal(U, "U6 channel orthogonality");
                  orthogonal(Z, "Z6 channel orthogonality");
                });
    for (bool scalar : {true, false})
      suite.run(std::string("U9 ") +
                    (scalar ? "scalar identity"
                            : "four fundamentals, total (0,2), complete "
                              "channel matrix") +
                    " against documented values",
                [&]
                {
                  u3::irrep f = scalar ? u3::irrep(0, 0) : u3::irrep(1, 0);
                  u3::irrep total = scalar ? u3::irrep(0, 0) : u3::irrep(0, 2);
                  std::vector<u3::irrep> channels =
                      scalar ? std::vector<u3::irrep>{{0, 0}}
                             : std::vector<u3::irrep>{{2, 0}, {0, 1}};
                  Eigen::MatrixXd U(channels.size(), channels.size());
                  for (int i = 0; i < int(channels.size()); ++i)
                    for (int j = 0; j < int(channels.size()); ++j)
                    {
                      auto v = u3::u3u9db().get(
                          f, f, f, f, channels[i], channels[i], channels[j],
                          channels[j], total, 1, 1, 1, 1, 1, 1);
                      require(v.size() == 1, "U9 block dimension");
                      U(i, j) = v[0];
                      ref.check(key("U9", irname(f), irname(total),
                                    irname(channels[i]), irname(channels[j])),
                                v[0]);
                      if (scalar)
                        near(v[0], 1, "Scalar U9");
                    }
                  orthogonal(U, "U9 channel orthogonality");
                });
    // Tutorial section 10: these full matrices include its AB=(1,1),
    // BC=(1,2) U6 block and AC=(2,2) Z6 block, with every rho entry.
    multiplicity_u6z6(suite, ref, {2, 0}, {0, 2}, {2, 1}, {2, 1}, 5);
    multiplicity_u6z6(suite, ref, {1, 1}, {1, 1}, {1, 1}, {1, 1}, 8);
    multiplicity_u6z6(suite, ref, {2, 2}, {1, 1}, {1, 1}, {2, 2}, 10);
    // Larger recouplings whose internal WigU3U2 calls cross the krans LOBPCG
    // thresholds (e.g. (4,3)x(3,4)->(0,0) and (1,1)).
    multiplicity_u6z6(suite, ref, {4, 3}, {3, 4}, {1, 0}, {1, 0}, 3, false);
    multiplicity_u9(suite, ref, {0, 0}, 8);
    multiplicity_u9(suite, ref, {1, 1}, 32);
    multiplicity_u9_general(suite, ref, {4, 3}, {3, 4}, {1, 0}, {0, 1}, {0, 0},
                            3);
    suite.run("U9 tutorial scalar-leg example against documented value and "
              "analytic identity",
              [&]
              {
                u3::irrep a(2, 0), zero(0, 0), total(4, 0);
                const auto v = u3::u3u9db().get_U3U9(
                    a, zero, zero, a, a, a, a, a, total, 1, 1, 1, 1, 1, 1);
                require(v.size() == 1, "Tutorial U9 block dimension");
                ref.check("U9tutorial:(2,0):(0,0):(0,0):(2,0):(4,0):",
                          v(0, 0, 0, 0, 0, 0));
                near(v(0, 0, 0, 0, 0, 0), 1, "Tutorial U9 scalar-leg identity");
              });
    suite.run("U9 single-zero, two-zero and transpose identities (all m)",
              [&]
              {
                u3::irrep z(0, 0), a(1, 1), b(2, 1), c(1, 2), d(1, 0);
                // Two-zero A=D=0 interchange with multiplicity m=2: (1,1)x(1,1)->(1,1)
                {
                  const auto v = u3::u3u9db().get_U3U9(
                      z, a, a, z, a, a, a, a, a, 1, 1, 2, 1, 1, 2);
                  const auto phi = u3::u3z6db().get_U3Z6(
                      a, z, a, a, a, 1, 2, a, 1, 2);
                  for (int i = 0; i < 2; ++i)
                    for (int j = 0; j < 2; ++j)
                      near(v(0, 0, i, 0, 0, j), phi(0, i, 0, j),
                           "U9 A=D=0 m=2 interchange");
                }
                // All single-zero positions (A,B,C,D,AB,AC,CD,BD,ABCD=0)
                // checked via orthogonality and transpose consistency.
                auto check_tr = [](const u3::irrep& A, const u3::irrep& B,
                                   const u3::irrep& C, const u3::irrep& D,
                                   const u3::irrep& AB, const u3::irrep& CD,
                                   const u3::irrep& AC, const u3::irrep& BD,
                                   const u3::irrep& ABCD)
                {
                  int rAB = u3::Rho(A, B, AB), rCD = u3::Rho(C, D, CD),
                      rABCD = u3::Rho(AB, CD, ABCD), rAC = u3::Rho(A, C, AC),
                      rBD = u3::Rho(B, D, BD), rACBD = u3::Rho(AC, BD, ABCD);
                  if (!rAB || !rCD || !rABCD || !rAC || !rBD || !rACBD) return;
                  const auto u1_s = u3::u3u9db().get_U3U9(
                      A, B, C, D, AB, CD, AC, BD, ABCD,
                      rAC, rBD, rABCD, rAB, rCD, rACBD);
                  std::vector<double> v1(u1_s.data().begin(), u1_s.data().end());
                  const u3::U3U9<std::vector<double>> u1(
                      std::move(v1), rAC, rBD, rABCD, rAB, rCD, rACBD);
                  const auto u2 = u3::u3u9db().get_U3U9(
                      A, C, B, D, AC, BD, AB, CD, ABCD,
                      rAB, rCD, rACBD, rAC, rBD, rABCD);
                  for (int id = 0; id < rAC; ++id)
                    for (int ie = 0; ie < rBD; ++ie)
                      for (int ic = 0; ic < rABCD; ++ic)
                        for (int ia = 0; ia < rAB; ++ia)
                          for (int ib = 0; ib < rCD; ++ib)
                            for (int iff = 0; iff < rACBD; ++iff)
                              near(u1(id, ie, ic, ia, ib, iff),
                                   u2(ia, ib, iff, id, ie, ic),
                                   "U9 transpose identity");
                };
                check_tr(z, a, b, c, a, a, b, b, a);
                check_tr(a, a, b, c, z, a, a, b, a);
                check_tr(b, c, a, a, a, z, a, b, a);
                check_tr(a, b, c, d, b, b, b, b, a);
              });
    suite.run("U6/Z6 single-zero, Z6->U6 unification and 48-fold symmetry",
              [&]
              {
                // Verify U6/Z6 single-zero closed forms against direct U6/Z6
                // solver and verify all 48 tetrahedral+conj orbit elements.
                const std::vector<u3::gelfand> empty_g;
                u3::irrep z(0, 0), A(2, 1), B(1, 0), C(0, 2);
                auto [ABs, mAB] = u3::decomposition(A, B);
                auto [BCs, mBC] = u3::decomposition(B, C);
                for (size_t i = 0; i < ABs.size(); ++i)
                {
                  if (mAB[i] != 1) continue;
                  auto AB = ABs[i];
                  auto [ABCs, mABC] = u3::decomposition(AB, C);
                  for (size_t k = 0; k < ABCs.size(); ++k)
                  {
                    if (mABC[k] != 1) continue;
                    auto ABC = ABCs[k];
                    for (size_t j = 0; j < BCs.size(); ++j)
                    {
                      if (mBC[j] != 1 || u3::Rho(A, BCs[j], ABC) != 1) continue;
                      auto BC = BCs[j];
                      double ref_v = u3::U6(A, empty_g, B, empty_g, ABC, empty_g,
                                            C, empty_g, AB, empty_g, 1, 1, BC,
                                            empty_g, 1, 1)(0, 0, 0, 0);
                      double db_v = u3::u3u6db().get_U3U6(
                          A, B, ABC, C, AB, 1, 1, BC, 1, 1)(0, 0, 0, 0);
                      near(db_v, ref_v, "U3 U6 48-fold canonical vs solver");
                    }
                  }
                }
                // Verify Z6 -> U6 for m > 1: (1,1) x (1,1) x (1,1) -> (1,1)
                u3::irrep o(1, 1);
                auto z_db = u3::u3z6db().get_U3Z6(o, o, o, o, o, 2, 2, o, 2, 2);
                auto z_sol = u3::Z6(o, empty_g, o, empty_g, o, empty_g, o, empty_g,
                                    o, empty_g, 2, 2, o, empty_g, 2, 2);
                for (size_t idx = 0; idx < z_sol.size(); ++idx)
                  near(z_db[idx], z_sol[idx], "U3 Z6->U6 unification m=2");
                // Verify U6 m > 1 reversal on non-symmetric irreps (dim(AB) > dim(BC))
                u3::irrep rA(3, 1), rB(1, 1), rC(1, 1), rABC(3, 1),
                          rAB(3, 1), rBC(1, 1);
                int m1 = u3::Rho(rA, rB, rAB), m2 = u3::Rho(rAB, rC, rABC),
                    m3 = u3::Rho(rB, rC, rBC), m4 = u3::Rho(rA, rBC, rABC);
                require(m1 == 2 && m2 == 2 && m3 == 2 && m4 == 2,
                        "U3 U6 m>1 reversal multiplicities");
                auto u_db = u3::u3u6db().get_U3U6(
                    rA, rB, rABC, rC, rAB, m1, m2, rBC, m3, m4);
                auto u_sol = u3::U6(
                    rA, empty_g, rB, empty_g, rABC, empty_g, rC, empty_g,
                    rAB, empty_g, m1, m2, rBC, empty_g, m3, m4);
                for (size_t idx = 0; idx < u_sol.size(); ++idx)
                  near(u_db[idx], u_sol[idx], "U3 U6 m>1 reversal");
              });

    suite.run("Phase 5: SO3 CGC/Racah/Fano zero-l bypasses and scalar decomposition",
              [&]
              {
                // Verify SO3_CGC zero-l bypasses against direct wig3jj (int & half-int).
                for (int l = 0; l <= 5; ++l)
                  for (int m = -l; m <= l; m += 2)
                  {
                    auto ref_cgc = [](int a, int b, int c, int ma, int mb, int mc)
                    {
                      double ph = ((-a + b - mc) % 4 == 0) ? 1.0 : -1.0;
                      return ph * std::sqrt(c + 1.0) *
                             utils::wigner::wig3jj(a, b, c, ma, mb, -mc);
                    };
                    near(utils::cgcs().get({0, l, l, 0, m, m}),
                         ref_cgc(0, l, l, 0, m, m), "SO3_CGC l1=0");
                    near(utils::cgcs().get({l, 0, l, m, 0, m}),
                         ref_cgc(l, 0, l, m, 0, m), "SO3_CGC l2=0");
                    near(utils::cgcs().get({l, l, 0, m, -m, 0}),
                         ref_cgc(l, l, 0, m, -m, 0), "SO3_CGC l3=0");
                  }
                // Verify SO3_Racah all 6 zero-l bypasses against direct wig6jj.
                auto check_racah = [](int a, int b, int c, int d, int e, int f)
                {
                  double got = utils::racahs().get(
                      {utils::UInt8(a), utils::UInt8(b), utils::UInt8(c),
                       utils::UInt8(d), utils::UInt8(e), utils::UInt8(f)});
                  double ph = ((a + b + d + c) % 4 == 0) ? 1.0 : -1.0;
                  double ref = ph * std::sqrt((e + 1.0) * (f + 1.0)) *
                               utils::wigner::wig6jj(a, b, e, d, c, f);
                  near(got, ref, "SO3_Racah zero-l bypass");
                };
                for (int a = 0; a <= 4; ++a)
                  for (int b = 0; b <= 4; ++b)
                    for (int c = std::abs(a - b); c <= a + b; c += 2)
                    {
                      check_racah(0, a, c, b, a, c);
                      check_racah(a, 0, c, b, a, b);
                      check_racah(a, b, c, 0, c, b);
                      check_racah(a, b, 0, c, c, a);
                      check_racah(a, a, b, b, 0, c);
                      check_racah(a, b, a, b, c, 0);
                    }
                // Verify SO3_Fano zero-l bypasses against direct wig9jj.
                auto check_fano = [](int l1, int l2, int l12, int l3, int l4,
                                     int l34, int l13, int l24, int ll)
                {
                  double got = utils::fanos().get(
                      {utils::UInt8(l1), utils::UInt8(l2), utils::UInt8(l12),
                       utils::UInt8(l3), utils::UInt8(l4), utils::UInt8(l34),
                       utils::UInt8(l13), utils::UInt8(l24), utils::UInt8(ll)});
                  double fac = std::sqrt((l12 + 1.0) * (l34 + 1.0) *
                                         (l13 + 1.0) * (l24 + 1.0));
                  double ref = fac * utils::wigner::wig9jj(
                                         l1, l2, l12, l3, l4, l34, l13, l24, ll);
                  near(got, ref, "SO3_Fano zero-l bypass");
                };
                for (int a = 0; a <= 3; ++a)
                  for (int b = 0; b <= 3; ++b)
                    for (int c = 0; c <= 3; ++c)
                      for (int ab = std::abs(a - b); ab <= a + b; ab += 2)
                        for (int bc = std::abs(b - c); bc <= b + c; bc += 2)
                          for (int ll = std::abs(ab - c); ll <= ab + c; ll += 2)
                          {
                            if (u2::mult(a, bc, ll) && ((a + bc + ll) & 1) == 0)
                            {
                              check_fano(a, b, ab, 0, c, c, a, bc, ll); // l3=0
                              check_fano(a, 0, a, b, c, bc, ab, c, ll); // l2=0
                            }
                            for (int ac = std::abs(a - c); ac <= a + c; ac += 2)
                              if (u2::mult(ac, b, ll) && ((ac + b + ll) & 1) == 0)
                                check_fano(a, b, ab, c, 0, c, ac, b, ll); // l4=0
                          }
                // Two-zero Fano (l1=l4=0)
                for (int b = 0; b <= 4; ++b)
                  for (int c = 0; c <= 4; ++c)
                    for (int ll = std::abs(b - c); ll <= b + c; ll += 2)
                      check_fano(0, b, b, c, 0, c, c, b, ll);

                // Scalar decomposition short-circuits
                auto [r1, m1] = u3::decomposition(u3::irrep(0, 0), u3::irrep(3, 2));
                require(r1.size() == 1 && r1[0] == u3::irrep(3, 2) && m1[0] == 1,
                        "u3::decomposition left scalar");
                auto [r2, m2] = u3::decomposition(u3::irrep(3, 2), u3::irrep(0, 0));
                require(r2.size() == 1 && r2[0] == u3::irrep(3, 2) && m2[0] == 1,
                        "u3::decomposition right scalar");
              });

    suite.run("U9 zero-copy SharedCoeffs: simultaneous live handles and clear() safety",
              [&]
              {
                u3::irrep z(0, 0), f(1, 1), a(1, 1), b(2, 1), c(1, 2), d(1, 0);
                // Non-const handles ensure operator[] and operator() resolve to
                // const overloads via C++20 requires constraints on U3U9<SharedCoeffs>.
                auto u1 = u3::u3u9db().get_U3U9(
                    f, f, f, f, f, f, f, f, f, 2, 2, 2, 2, 2, 2);
                require(u1.size() == 64 && !u1.empty(), "U9 handle u1 size");
                const double* ptr1 = u1.data().data();
                std::span<const double> sp1 = u1.data();
                require(sp1.size() == 64 && sp1.data() == ptr1,
                        "SharedCoeffs implicit std::span conversion");
                std::vector<double> snap1(u1.data().begin(), u1.data().end());

                // Fetch a second distinct block, its transpose, and a two-zero block
                // on the same thread while u1 remains live.
                int rAB = u3::Rho(a, b, b), rCD = u3::Rho(c, d, b),
                    rABCD = u3::Rho(b, b, a), rAC = u3::Rho(a, c, b),
                    rBD = u3::Rho(b, d, b), rACBD = u3::Rho(b, b, a);
                auto u2 = u3::u3u9db().get_U3U9(
                    a, b, c, d, b, b, b, b, a, rAC, rBD, rABCD, rAB, rCD, rACBD);
                auto u2_tr = u3::u3u9db().get_U3U9(
                    a, c, b, d, b, b, b, b, a, rAB, rCD, rACBD, rAC, rBD, rABCD);
                auto u3_z = u3::u3u9db().get_U3U9(
                    z, f, f, z, f, f, f, f, f, 1, 1, 2, 1, 1, 2);
                std::vector<double> snap2(u2.data().begin(), u2.data().end());
                std::vector<double> snap2_tr(u2_tr.data().begin(), u2_tr.data().end());
                std::vector<double> snap3(u3_z.data().begin(), u3_z.data().end());

                // Verify u1 was not overwritten by subsequent lookups.
                for (size_t i = 0; i < snap1.size(); ++i)
                  near(u1[i], snap1[i], "u1 intact after subsequent U9 lookups");
                near(u1(1, 0, 1, 0, 1, 0),
                     snap1[((((1 * 2 + 0) * 2 + 1) * 2 + 0) * 2 + 1) * 2 + 0],
                     "non-const u1(...) matches snapshot");
#ifdef U3LIB_ENABLE_U3U9_CACHE
                auto u1_hit = u3::u3u9db().get_U3U9(
                    f, f, f, f, f, f, f, f, f, 2, 2, 2, 2, 2, 2);
                require(u1_hit.data().data() == ptr1,
                        "U9 cache hit returns zero-copy shared buffer");
#endif
                // Verify transpose symmetry directly across two live handles.
                for (int id = 0; id < rAC; ++id)
                  for (int ie = 0; ie < rBD; ++ie)
                    for (int ic = 0; ic < rABCD; ++ic)
                      for (int ia = 0; ia < rAB; ++ia)
                        for (int ib = 0; ib < rCD; ++ib)
                          for (int iff = 0; iff < rACBD; ++iff)
                            near(u2(id, ie, ic, ia, ib, iff),
                                 u2_tr(ia, ib, iff, id, ie, ic),
                                 "Simultaneous live U9 transpose handles");

                // Clear the cache and verify all live handles remain valid.
                u3::u3u9db().clear();
                for (size_t i = 0; i < snap1.size(); ++i)
                  near(u1[i], snap1[i], "u1 survives u3u9db().clear()");
                for (size_t i = 0; i < snap2.size(); ++i)
                  near(u2[i], snap2[i], "u2 survives u3u9db().clear()");
                for (size_t i = 0; i < snap2_tr.size(); ++i)
                  near(u2_tr[i], snap2_tr[i], "u2_tr survives u3u9db().clear()");
                for (size_t i = 0; i < snap3.size(); ++i)
                  near(u3_z[i], snap3[i], "two-zero u3_z survives u3u9db().clear()");
              });

    suite.run("U6/Z6 zero-copy SharedCoeffs: simultaneous live handles and clear() safety",
              [&]
              {
                u3::irrep z(0, 0), f(1, 1), b(2, 1), c(1, 2), g(2, 2);
                // Non-const handles test C++20 requires constraints on U3U6/U3Z6<SharedCoeffs>.
                auto u1 = u3::u3u6db().get_U3U6(f, f, f, f, f, 2, 2, f, 2, 2);
                auto z1 = u3::u3z6db().get_U3Z6(f, f, f, f, f, 2, 2, f, 2, 2);
                require(u1.size() == 16 && !u1.empty(), "U6 handle u1 size");
                require(z1.size() == 16 && !z1.empty(), "Z6 handle z1 size");
                const double* u1_ptr = u1.data().data();
                const double* z1_ptr = z1.data().data();
                std::span<const double> usp = u1.data();
                std::span<const double> zsp = z1.data();
                require(usp.size() == 16 && usp.data() == u1_ptr,
                        "U6 SharedCoeffs implicit std::span");
                require(zsp.size() == 16 && zsp.data() == z1_ptr,
                        "Z6 SharedCoeffs implicit std::span");

                // Legacy value conversions (used by SAM get_u3phi / vector callers).
                std::vector<double> u1_snap = u3::u3u6db().get(f, f, f, f, f, 2, 2, f, 2, 2);
                std::vector<double> z1_snap = u3::u3z6db().get(f, f, f, f, f, 2, 2, f, 2, 2);
                u3::U3U6<u3::coeffs_t> u1_owned = u1;
                u3::U3Z6<u3::coeffs_t> z1_owned = z1;
                require(u1_owned.size() == 16 && z1_owned.size() == 16,
                        "U3U6/U3Z6<SharedCoeffs> -> <coeffs_t>");

                // Fetch reversed U6, Phi (A=0) Z6, and single-zero blocks while u1/z1 stay live.
                int rAB = u3::Rho(b, f, g), rABC = u3::Rho(g, c, f),
                    rBC = u3::Rho(f, c, f), rABCr = u3::Rho(b, f, f);
                auto u2 = u3::u3u6db().get_U3U6(b, f, f, c, g, rAB, rABC, f, rBC, rABCr);
                auto z_phi = u3::u3z6db().get_U3Z6(f, z, f, f, f, 1, 2, f, 1, 2);
                auto u_zero = u3::u3u6db().get_U3U6(z, f, f, f, f, 1, 2, f, 2, 1);
                std::vector<double> u2_snap(u2.data().begin(), u2.data().end());
                std::vector<double> phi_snap(z_phi.data().begin(), z_phi.data().end());
                std::vector<double> uz_snap(u_zero.data().begin(), u_zero.data().end());

                for (size_t i = 0; i < 16; ++i)
                {
                  near(u1[i], u1_snap[i], "u1 intact after subsequent U6/Z6 lookups");
                  near(z1[i], z1_snap[i], "z1 intact after subsequent U6/Z6 lookups");
                }
                near(u1(1, 0, 1, 0), u1_owned(1, 0, 1, 0), "non-const u1(...)");
                near(z1(1, 0, 1, 0), z1_owned(1, 0, 1, 0), "non-const z1(...)");
#ifdef U3LIB_ENABLE_U3U6_CACHE
                auto u1_hit = u3::u3u6db().get_U3U6(f, f, f, f, f, 2, 2, f, 2, 2);
                require(u1_hit.data().data() == u1_ptr,
                        "U6 cache hit returns zero-copy shared buffer");
#endif
#ifdef U3LIB_ENABLE_U3Z6_CACHE
                auto z1_hit = u3::u3z6db().get_U3Z6(f, f, f, f, f, 2, 2, f, 2, 2);
                require(z1_hit.data().data() == z1_ptr,
                        "Z6 cache hit returns zero-copy shared buffer");
#endif
                // Clear both caches and verify all live handles survive intact.
                u3::u3u6db().clear();
                u3::u3z6db().clear();
                for (size_t i = 0; i < 16; ++i)
                {
                  near(u1[i], u1_snap[i], "u1 survives clear()");
                  near(z1[i], z1_snap[i], "z1 survives clear()");
                }
                for (size_t i = 0; i < u2_snap.size(); ++i)
                  near(u2[i], u2_snap[i], "u2 survives clear()");
                for (size_t i = 0; i < phi_snap.size(); ++i)
                  near(z_phi[i], phi_snap[i], "z_phi survives clear()");
                for (size_t i = 0; i < uz_snap.size(); ++i)
                  near(u_zero[i], uz_snap[i], "u_zero survives clear()");
              });
  }
} // namespace test

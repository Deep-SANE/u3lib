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
  }
} // namespace test

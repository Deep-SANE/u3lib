#pragma once
#include "test_helpers.h"
namespace test
{
  inline void canonical(Suite& suite, Reference& ref)
  {
    for (const auto& x : couplings())
      suite.run(
          "Canonical coefficients " + label(x) +
              " against documented values and normalization",
          [&]
          {
            auto ga = u3::gelfandBasis(x.a), gb = u3::gelfandBasis(x.b),
                 gc = u3::gelfandBasis(x.c);
            int rho = u3::Rho(x.a, x.b, x.c);
            require(rho > 0, "Forbidden test coupling");
            auto coeff = u3::WigU3U2(x.a, x.b, x.c, rho, -1, ga, gb, gc);
            // One representative per U(2) irrep; store every allowed reduced
            // row.
            for (auto a : ga)
              if (a.n11() == a.n12())
                for (auto b : gb)
                  if (b.n11() == b.n12())
                    for (auto c : gc)
                      if (c.n11() == c.n12())
                      {
                        auto acc = coeff.find_row(a.n12(), a.n22(), b.n12(),
                                                  b.n22(), c.n12(), c.n22());
                        if (!acc.allowed)
                          continue;
                        auto u3u2 = u3::wigU3U2db().get_U3U2(
                            x.a.n13(), x.a.n23(), x.a.n33(), a.n12(), a.n22(),
                            x.b.n13(), x.b.n23(), x.b.n33(), b.n12(), b.n22(),
                            x.c.n13(), x.c.n23(), x.c.n33(), c.n12(), c.n22());
                        require(u3u2.size() == size_t(rho), "U3U2 size");
                        for (int r = 0; r < rho; ++r)
                        {
                          near(u3u2(r), coeff.get(acc, r), "U3U2 agreement");
                          ref.check(key(label(x), int(a.n12()), int(a.n22()),
                                        int(b.n12()), int(b.n22()),
                                        int(c.n12()), int(c.n22()), r),
                                    coeff.get(acc, r));
                        }
                      }
            // Reconstruct full canonical CG columns for EVERY output Gelfand
            // state.
            for (auto c : gc)
            {
              auto ids = u3::expand_to_uncoupled(c, ga, gb);
              Eigen::MatrixXd v = Eigen::MatrixXd::Zero(ids.size(), rho);
              for (int i = 0; i < int(ids.size()); ++i)
              {
                auto a = ga[ids[i].first], b = gb[ids[i].second];
                auto acc = coeff.find_row(a.n12(), a.n22(), b.n12(), b.n22(),
                                          c.n12(), c.n22());
                if (!acc.allowed)
                  continue;
                double cg = utils::cgcs().get(
                    {a.Lambdax2(), b.Lambdax2(), c.Lambdax2(), a.MLambdax2(),
                     b.MLambdax2(), c.MLambdax2()});
                v.row(i) = cg * coeff.get_row(acc);
                if (x.c.lam() == 0 && x.c.mu() == 0)
                  near(v(i, 0),
                       a.conjugate() == b
                           ? a.conjugate_phase() / std::sqrt(double(ga.size()))
                           : 0,
                       "Analytic singlet phase");
                if (x.a.lam() == 0 && x.a.mu() == 0)
                  near(v(i, 0), 1, "Analytic scalar identity");
              }
              orthogonal(v, "Full canonical CG orthonormality");
            }
          });

    suite.run("Analytic WigU3U2 closed forms and 12-fold S3xZ2 symmetry",
              [&]
              {
                // Compare wigU3U2db (analytic + 12-fold remap) against direct
                // WigU3U2 solver across scalars, fund, antifund, 2x1-row,
                // 2xdual-1-row, and full 12-element non-analytic orbits.
                std::vector<std::tuple<u3::irrep, u3::irrep, u3::irrep>> cases = {
                    {{0, 0}, {2, 1}, {2, 1}},
                    {{2, 1}, {0, 0}, {2, 1}},
                    {{2, 1}, {1, 2}, {0, 0}},
                    {{2, 1}, {1, 0}, {3, 1}},
                    {{2, 1}, {1, 0}, {1, 2}},
                    {{2, 1}, {1, 0}, {2, 0}},
                    {{2, 1}, {0, 1}, {1, 1}},
                    {{2, 1}, {0, 1}, {3, 0}},
                    {{2, 1}, {0, 1}, {2, 2}},
                    {{1, 0}, {2, 1}, {3, 1}}, // swapped fundamental
                    {{2, 1}, {1, 1}, {1, 0}}, // crossed fundamental
                    {{3, 0}, {2, 0}, {5, 0}}, // 1-row k=0
                    {{3, 0}, {2, 0}, {3, 1}}, // 1-row k=1
                    {{3, 0}, {2, 0}, {1, 2}}, // 1-row k=2
                    {{0, 3}, {0, 2}, {0, 5}}, // dual 1-row k=0
                    {{0, 3}, {0, 2}, {2, 1}}, // dual 1-row k=2
                    {{3, 0}, {1, 3}, {0, 2}}, // crossed 2x1-row
                    {{2, 1}, {2, 0}, {2, 2}}, // non-analytic general m=1
                };
                for (const auto& [A, B, C] : cases)
                {
                  for (int op = 0; op < 12; ++op)
                  {
                    u3::irrep tA = A, tB = B, tC = C;
                    for (int s = 0; s < 4 && u3::detail::kWig12Steps[op][s] != 0;
                         ++s)
                      u3::detail::apply_wigu3_triple_step(
                          u3::detail::kWig12Steps[op][s], tA, tB, tC);
                    auto ga = u3::gelfandBasis(tA), gb = u3::gelfandBasis(tB),
                         gc = u3::gelfandBasis(tC);
                    auto ref_tbl = u3::WigU3U2(tA, tB, tC, 1, -1, ga, gb, gc);
                    auto db_tbl = u3::wigU3U2db().get_coeffs(tA, tB, tC);
                    require(bool(db_tbl) && db_tbl->size() == ref_tbl.size(),
                            "WigU3U2 analytic/12-fold size match");
                    for (std::size_t row = 0; row < ref_tbl.size(); ++row)
                      near(db_tbl->get_scalar(row), ref_tbl.get_scalar(row),
                           "WigU3U2 analytic/12-fold vs solver", 1e-11, 1e-11);
                  }
                }
              });
  }
} // namespace test

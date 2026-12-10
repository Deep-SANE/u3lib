#include <algorithm>
#include <cmath>
#include <tuple>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include <U3generatorsRME.h>

#include "test_helpers.h"

namespace
{
  // Verify that a null-space problem crosses the krans LOBPCG routing
  // thresholds (size >= 10000 and cols > 5 * nullity), that LOBPCG converges
  // directly without falling back to QR when NULLSPACE_SOLVER_KRANS is active,
  // and that it reproduces the exact QR canonicalized basis with matching
  // signs and multiplicity ordering.
  template <class Matrix>
  void verify_lobpcg_route(const Matrix& mat, int nullity,
                           const std::string& label)
  {
    test::require(nullity > 0, label + ": positive nullity");
    test::require(mat.size() >= 10000,
                  label + ": matrix size must be >= 10000 for LOBPCG route");
    test::require(mat.cols() > 5 * nullity,
                  label + ": cols must exceed 5 * nullity for LOBPCG route");

    Eigen::MatrixXd qr_res = utils::null_space(mat);
    test::require(qr_res.rows() == mat.cols() && qr_res.cols() == nullity,
                  label + ": QR basis shape");
    test::near(utils::nullspace_error(mat, qr_res), 0.0,
               label + ": QR null-space residual", 1e-10, 0.0);
    test::orthogonal(qr_res, label + ": QR basis orthonormality");

#if defined(NULLSPACE_SOLVER_KRANS)
    // Run libkrans LOBPCG directly with a fixed RNG seed and the exact solver
    // options used in utils::null_space_krans so the test is deterministic and
    // a silent QR fall-back cannot hide failure.
    const auto n = mat.cols();
    krans::EigenSparseMatrixAdapter A(mat);
    krans::EigenVectorFactory vf(static_cast<std::size_t>(n), /*seed=*/42u);

    krans::solvers::LOBPCGOptions opt;
    opt.nev = static_cast<std::size_t>(nullity);
    opt.nullity_known = nullity;
    opt.block_size =
        std::max<std::size_t>(static_cast<std::size_t>(nullity) + 8, 16);
    opt.tol_abs = 1e-14;
    opt.tol_rel = 1e-14;

    auto basis = krans::solvers::find_nullspace_lobpcg(A, vf, opt);
    test::require(static_cast<int>(basis.size()) == nullity,
                  label + ": LOBPCG converged to full nullity");

    Eigen::MatrixXd lobpcg_res(n, nullity);
    for (int i = 0; i < nullity; ++i)
      lobpcg_res.col(i) =
          dynamic_cast<krans::EigenVectorAdapter&>(*basis[i]).view();

#ifdef FIX_MULTIS_AMBIGUITY
    Eigen::MatrixXd res_t = lobpcg_res.transpose();
    utils::ReducedRowEchelon(res_t);
    lobpcg_res = res_t.transpose();
    utils::GramSchmidt(lobpcg_res);
#endif
    utils::SignConvention(lobpcg_res, 1e-12);

    test::near(utils::nullspace_error(mat, lobpcg_res), 0.0,
               label + ": direct LOBPCG null-space residual", 1e-10, 0.0);
    test::orthogonal(lobpcg_res, label + ": direct LOBPCG orthonormality");
    test::near((lobpcg_res - qr_res).norm(), 0.0,
               label + ": direct LOBPCG vs QR Frobenius norm", 1e-9, 0.0);
    for (int i = 0; i < lobpcg_res.rows(); ++i)
      for (int j = 0; j < lobpcg_res.cols(); ++j)
        test::near(lobpcg_res(i, j), qr_res(i, j),
                   label + ": direct LOBPCG vs QR entry agreement", 1e-10,
                   1e-10);

    Eigen::MatrixXd krans_res = utils::null_space_krans(mat, nullity);
    test::near((krans_res - qr_res).norm(), 0.0,
               label + ": null_space_krans vs QR Frobenius norm", 1e-9, 0.0);
#endif
  }

  // Build Gelfand conjugation permutation from irrep basis gs to conjugate
  // basis bs.
  std::vector<int> conjugate_permutation(const std::vector<u3::gelfand>& gs,
                                         const std::vector<u3::gelfand>& bs)
  {
    std::vector<int> perm(gs.size());
    for (int i = 0; i < int(gs.size()); ++i)
    {
      auto it = std::find(bs.begin(), bs.end(), gs[i].conjugate());
      test::require(it != bs.end(), "Missing conjugate Gelfand pattern");
      perm[i] = int(std::distance(bs.begin(), it));
    }
    return perm;
  }

  // Check full canonical CG orthonormality across all output Gelfand states
  // (and analytic singlet phase when C = (0,0)).
  void check_canonical_orthonormality(const u3::irrep& a, const u3::irrep& b,
                                      const u3::irrep& c)
  {
    auto ga = u3::gelfandBasis(a), gb = u3::gelfandBasis(b),
         gc = u3::gelfandBasis(c);
    int rho = u3::Rho(a, b, c);
    test::require(rho > 0, "Allowed coupling");
    auto coeff = u3::WigU3U2(a, b, c, rho, -1, ga, gb, gc);
    for (auto g : gc)
    {
      auto ids = u3::expand_to_uncoupled(g, ga, gb);
      Eigen::MatrixXd v = Eigen::MatrixXd::Zero(ids.size(), rho);
      for (int i = 0; i < int(ids.size()); ++i)
      {
        auto ga_i = ga[ids[i].first], gb_i = gb[ids[i].second];
        auto acc = coeff.find_row(ga_i.n12(), ga_i.n22(), gb_i.n12(),
                                  gb_i.n22(), g.n12(), g.n22());
        if (!acc.allowed)
          continue;
        double cg = utils::cgcs().get(
            {ga_i.Lambdax2(), gb_i.Lambdax2(), g.Lambdax2(), ga_i.MLambdax2(),
             gb_i.MLambdax2(), g.MLambdax2()});
        v.row(i) = cg * coeff.get_row(acc);
        if (c.lam() == 0 && c.mu() == 0)
          test::near(v(i, 0),
                     ga_i.conjugate() == gb_i
                         ? ga_i.conjugate_phase() / std::sqrt(double(ga.size()))
                         : 0.0,
                     "Analytic singlet phase");
      }
      test::orthogonal(v, "Full canonical CG orthonormality");
    }
  }
} // namespace

int main(int argc, char** argv)
{
  u3::initialize(&argc, &argv);
  test::Suite suite;

  // -------------------------------------------------------------------------
  // 1. Canonical / physical coupling null-space route (E23E12 -> LOBPCG)
  // -------------------------------------------------------------------------
  suite.run(
      "Nullspace E23E12 (4,3)x(3,4)->(3,3) (rho=4): LOBPCG route vs QR",
      [&]
      {
        u3::irrep a(4, 3), b(3, 4), c(3, 3);
        auto ga = u3::gelfandBasis(a), gb = u3::gelfandBasis(b),
             gc = u3::gelfandBasis(c);
        auto idx = u3::expand_to_uncoupled(gc[0], ga, gb);
        auto mat = u3::E23E12(ga, gb, idx);
        verify_lobpcg_route(mat, u3::Rho(a, b, c), "E23E12 (4,3)x(3,4)->(3,3)");
      });

  suite.run(
      "Nullspace E23E12 (4,4)x(4,4)->(4,4) (rho=5): LOBPCG route, canonical "
      "and physical CG identities",
      [&]
      {
        u3::irrep a(4, 4);
        auto ga = u3::gelfandBasis(a);
        int rho = u3::Rho(a, a, a);
        test::require(rho == 5, "Expected rho=5 for (4,4)x(4,4)->(4,4)");
        auto idx = u3::expand_to_uncoupled(ga[0], ga, ga);
        auto mat = u3::E23E12(ga, ga, idx);
        verify_lobpcg_route(mat, rho, "E23E12 (4,4)x(4,4)->(4,4)");
        check_canonical_orthonormality(a, a, a);

        auto pa = u3::physicalBasis(a);
        auto [indices, coeffs] = u3::WigU3SO3(rho, pa, pa, pa);
        test::require(!coeffs.empty(), "Nonempty physical coefficient block");
        for (int z = 0; z < int(pa.size()); ++z)
        {
          int nk = pa[z].kappa();
          Eigen::MatrixXd gram = Eigen::MatrixXd::Zero(nk * rho, nk * rho);
          for (int t = 0; t < int(indices.size()); ++t)
          {
            auto [ia, ib, ic] = indices[t];
            if (ic != z)
              continue;
            const auto& v = coeffs[t];
            for (int ka = 0; ka < pa[ia].kappa(); ++ka)
              for (int kb = 0; kb < pa[ib].kappa(); ++kb)
              {
                Eigen::VectorXd row(nk * rho);
                for (int kc = 0; kc < nk; ++kc)
                  for (int r = 0; r < rho; ++r)
                    row[kc * rho + r] = v(ka, kb, kc, r);
                gram += row * row.transpose();
              }
          }
          test::near(
              (gram - Eigen::MatrixXd::Identity(nk * rho, nk * rho)).norm(),
              0.0, "Physical reduced-CG orthogonality (rho=5)", 1e-9, 0.0);
        }
      });

  suite.run(
      "Nullspace E23E12 (6,5)x(5,6)->(2,2) (rho=3, >1M entries): LOBPCG route "
      "and full canonical orthonormality",
      [&]
      {
        u3::irrep a(6, 5), b(5, 6), c(2, 2);
        auto ga = u3::gelfandBasis(a), gb = u3::gelfandBasis(b),
             gc = u3::gelfandBasis(c);
        auto idx = u3::expand_to_uncoupled(gc[0], ga, gb);
        auto mat = u3::E23E12(ga, gb, idx);
        test::require(mat.size() > 1000000, "Expected >1M dense entries");
        verify_lobpcg_route(mat, u3::Rho(a, b, c), "E23E12 (6,5)x(5,6)->(2,2)");
        check_canonical_orthonormality(a, b, c);
      });

  suite.run(
      "Nullspace E23E12 (6,6)x(6,6)->(0,0) (rho=1, ~2.9M entries): LOBPCG "
      "route and analytic singlet phases",
      [&]
      {
        u3::irrep a(6, 6), zero(0, 0);
        auto ga = u3::gelfandBasis(a), gz = u3::gelfandBasis(zero);
        auto idx = u3::expand_to_uncoupled(gz[0], ga, ga);
        auto mat = u3::E23E12(ga, ga, idx);
        test::require(mat.size() > 2000000, "Expected >2M dense entries");
        verify_lobpcg_route(mat, 1, "E23E12 (6,6)x(6,6)->(0,0)");
        check_canonical_orthonormality(a, a, zero);
      });

  // -------------------------------------------------------------------------
  // 2. Physical SU(3)>SO(3) transformation null-space route (Lprojection)
  // -------------------------------------------------------------------------
  suite.run(
      "Nullspace Lprojection (13,14)/(14,13) L=1,2,3 (kappa=1,2): LOBPCG "
      "route, lowering and distinct-irrep conjugation",
      [&]
      {
        u3::irrep ir(13, 14), bar(14, 13);
        auto gs = u3::gelfandBasis(ir), bs = u3::gelfandBasis(bar);
        auto perm = conjugate_permutation(gs, bs);
        for (int L : {1, 2, 3})
        {
          u3::physicalvector p(ir, L), pbar(bar, L);
          auto cano = u3::expand_to_gelfand(L, gs);
          auto Lproj = u3::Lprojection(gs, cano);
          verify_lobpcg_route(Lproj, p.kappa(),
                              "Lproj (13,14) L=" + std::to_string(L));

          auto [ids, vs] = u3::phys_to_cano_allM(p, gs);
          auto [bids, bvs] = u3::phys_to_cano_allM(pbar, bs);
          auto lowerids = ids[0];
          Eigen::MatrixXd lowerv = vs[0];
          for (int M = L; M >= -L; --M)
          {
            auto f = test::full(ids[L - M], vs[L - M], int(gs.size()));
            auto bf = test::full(bids[L + M], bvs[L + M], int(bs.size()));
            auto [sids, sv] = u3::phys_to_cano(p, M, gs);
            test::near((f - test::full(sids, sv, int(gs.size()))).norm(), 0.0,
                       "Single/all-M agreement", 1e-9, 0.0);
            test::orthogonal(f, "Physical basis orthonormality");
            if (M < L)
            {
              auto next = u3::lowerM(p, M, gs, lowerids, lowerv);
              lowerids = next.first;
              lowerv = next.second;
            }
            test::near((f - test::full(lowerids, lowerv, int(gs.size()))).norm(),
                       0.0, "Explicit L_- lowering", 1e-9, 0.0);
            Eigen::MatrixXd mapped = Eigen::MatrixXd::Zero(bs.size(), f.cols());
            for (int i = 0; i < int(gs.size()); ++i)
              mapped.row(perm[i]) = gs[i].conjugate_phase() * f.row(i);
            double phase = test::sign(13 + 14 - L + M);
            test::near((mapped - phase * bf).norm(), 0.0,
                       "Distinct-irrep conjugation (13,14)<->(14,13)", 1e-9,
                       0.0);
          }
        }
      });

  suite.run(
      "Nullspace Lprojection (14,14) L=0,2,3,4,5,6 (kappa=1..4): LOBPCG "
      "route, self-conjugate D and RME_Q",
      [&]
      {
        u3::irrep ir(14, 14);
        auto gs = u3::gelfandBasis(ir);
        auto perm = conjugate_permutation(gs, gs);
        for (int L : {0, 2, 3, 4, 5, 6})
        {
          u3::physicalvector p(ir, L);
          auto cano = u3::expand_to_gelfand(L, gs);
          auto Lproj = u3::Lprojection(gs, cano);
          verify_lobpcg_route(Lproj, p.kappa(),
                              "Lproj (14,14) L=" + std::to_string(L));

          auto [ids, vs] = u3::phys_to_cano_allM(p, gs);
          Eigen::MatrixXd D;
          for (int M = L; M >= -L; --M)
          {
            auto f = test::full(ids[L - M], vs[L - M], int(gs.size()));
            auto bf = test::full(ids[L + M], vs[L + M], int(gs.size()));
            auto [sids, sv] = u3::phys_to_cano(p, M, gs);
            test::near((f - test::full(sids, sv, int(gs.size()))).norm(), 0.0,
                       "Single/all-M agreement", 1e-9, 0.0);
            test::orthogonal(f, "Physical basis orthonormality");
            // Check the one-step L_- ladder relation at every M (including
            // across the M=0 -> -1 conjugation seam) without chaining 2L
            // unrenormalized steps past M=0, which amplifies L'>L truncation.
            if (M < L)
            {
              auto [lids, lv] = u3::lowerM(p, M, gs, ids[L - (M + 1)],
                                           vs[L - (M + 1)]);
              test::near((f - test::full(lids, lv, int(gs.size()))).norm(),
                         0.0, "One-step L_- lowering", 1e-9, 0.0);
            }
            Eigen::MatrixXd mapped = Eigen::MatrixXd::Zero(gs.size(), f.cols());
            for (int i = 0; i < int(gs.size()); ++i)
              mapped.row(perm[i]) = gs[i].conjugate_phase() * f.row(i);
            double phase = test::sign(L - M);
            Eigen::MatrixXd d = phase * bf.transpose() * mapped;
            if (M == L)
              D = d;
            test::near((d - D).norm(), 0.0, "D matrix M independence", 1e-9,
                       0.0);
            test::near((mapped - phase * bf * D).norm(), 0.0,
                       "Self-conjugate reconstruction", 1e-9, 0.0);
            test::near((D - D.transpose()).norm(), 0.0, "D symmetry", 1e-9,
                       0.0);
            test::near(
                (D * D - Eigen::MatrixXd::Identity(D.rows(), D.cols())).norm(),
                0.0, "D squared = I", 1e-9, 0.0);
          }
        }

        // Physical quadrupole generator RMEs on LOBPCG-solved subspaces:
        u3::physicalvector p4(ir, 4), p2(ir, 2);
        test::require(p4.kappa() == 3 && p2.kappa() == 2,
                      "Expected kappa(14,14; L=4)=3 and kappa(14,14; L=2)=2");
        std::vector<int> bk44, kk44, bk42, kk42, bk24, kk24;
        auto q44 = u3::RME_Q(p4, p4, bk44, kk44);
        test::require(q44.rows() == 3 && q44.cols() == 3, "RME_Q 4->4 shape");
        test::near((q44 - q44.transpose()).norm(), 0.0,
                   "RME_Q (14,14) L=4 symmetry", 1e-9, 0.0);

        auto q42 = u3::RME_Q(p4, p2, bk42, kk42);
        auto q24 = u3::RME_Q(p2, p4, bk24, kk24);
        test::require(q42.rows() == 3 && q42.cols() == 2, "RME_Q 4->2 shape");
        test::require(q24.rows() == 2 && q24.cols() == 3, "RME_Q 2->4 shape");
        test::require(bk24 == std::vector<int>({0, 1}) &&
                          kk24 == std::vector<int>({0, 1, 2}),
                      "RME_Q m=-2 zero-based kappa indices");
        test::near((q24 - q42.transpose()).norm(), 0.0,
                   "RME_Q (14,14) m=-2 transpose relation", 1e-9, 0.0);
      });

  suite.run(
      "Nullspace Lprojection (20,20) L=4 and (24,24) L=6: larger LOBPCG "
      "systems, lowering and self-conjugate D",
      [&]
      {
        for (auto [n, L, expected_kappa] :
             std::vector<std::tuple<int, int, int>>{{20, 4, 3}, {24, 6, 4}})
        {
          u3::irrep ir(n, n);
          auto gs = u3::gelfandBasis(ir);
          auto perm = conjugate_permutation(gs, gs);
          u3::physicalvector p(ir, L);
          test::require(p.kappa() == expected_kappa, "Expected kappa");

          auto cano = u3::expand_to_gelfand(L, gs);
          auto Lproj = u3::Lprojection(gs, cano);
          verify_lobpcg_route(Lproj, p.kappa(),
                              "Lproj (" + std::to_string(n) + "," +
                                  std::to_string(n) + ") L=" +
                                  std::to_string(L));

          auto [ids_L, T_L] = u3::phys_to_cano(p, L, gs);
          auto [ids_Lm1, T_Lm1] = u3::phys_to_cano(p, L - 1, gs);
          auto [ids_mL, T_mL] = u3::phys_to_cano(p, -L, gs);
          test::near(utils::nullspace_error(Lproj, T_L), 0.0,
                     "phys_to_cano Lproj residual", 1e-10, 0.0);
          test::orthogonal(T_L, "phys_to_cano HWS orthonormality");

          auto [low_ids, low_T] = u3::lowerM(p, L - 1, gs, ids_L, T_L);
          test::near((test::full(ids_Lm1, T_Lm1, int(gs.size())) -
                      test::full(low_ids, low_T, int(gs.size())))
                         .norm(),
                     0.0, "L_- lowering at M=L-1", 1e-9, 0.0);

          auto f = test::full(ids_L, T_L, int(gs.size()));
          auto bf = test::full(ids_mL, T_mL, int(gs.size()));
          Eigen::MatrixXd mapped = Eigen::MatrixXd::Zero(gs.size(), f.cols());
          for (int i = 0; i < int(gs.size()); ++i)
            mapped.row(perm[i]) = gs[i].conjugate_phase() * f.row(i);
          Eigen::MatrixXd D = bf.transpose() * mapped;
          test::near((mapped - bf * D).norm(), 0.0, "D reconstruction", 1e-9,
                     0.0);
          test::near((D - D.transpose()).norm(), 0.0, "D symmetry", 1e-9, 0.0);
          test::near(
              (D * D - Eigen::MatrixXd::Identity(D.rows(), D.cols())).norm(),
              0.0, "D squared = I", 1e-9, 0.0);
        }
      });

  // -------------------------------------------------------------------------
  // 3. Fallback resilience on high-multiplicity LOBPCG orthonormalization case
  // -------------------------------------------------------------------------
  suite.run(
      "Nullspace Lprojection (18,18) L=17 (kappa=8): safe completion and QR "
      "agreement",
      [&]
      {
        u3::irrep ir(18, 18);
        auto gs = u3::gelfandBasis(ir);
        u3::physicalvector p(ir, 17);
        test::require(p.kappa() == 8, "Expected kappa(18,18; L=17)=8");

        auto cano = u3::expand_to_gelfand(17, gs);
        auto Lproj = u3::Lprojection(gs, cano);
        test::require(Lproj.size() >= 10000 && Lproj.cols() > 5 * p.kappa(),
                      "Enters LOBPCG dispatch");

        auto [ids, T] = u3::phys_to_cano(p, 17, gs);
        test::require(T.rows() == Lproj.cols() && T.cols() == p.kappa(),
                      "Output shape");
        test::near(utils::nullspace_error(Lproj, T), 0.0,
                   "Lproj null-space residual", 1e-10, 0.0);
        test::orthogonal(T, "Physical HWS orthonormality");

        Eigen::MatrixXd qr_ref = utils::null_space(Lproj);
        test::near((T - qr_ref).norm(), 0.0,
                   "phys_to_cano vs QR agreement on (18,18) L=17", 1e-9, 0.0);
      });

  // -------------------------------------------------------------------------
  // 4. Thread-safety of concurrent null_space_krans LOBPCG calls under OpenMP
  // -------------------------------------------------------------------------
#if defined(_OPENMP) && defined(NULLSPACE_SOLVER_KRANS)
  suite.run(
      "Nullspace OpenMP concurrency: parallel null_space_krans LOBPCG calls "
      "match serial solves",
      [&]
      {
        struct Job
        {
          Eigen::SparseMatrix<double> mat;
          int nullity;
        };
        std::vector<Job> jobs;
        // Add three E23E12 and three Lprojection LOBPCG-sized problems:
        for (auto [a, b, c] :
             std::vector<std::tuple<u3::irrep, u3::irrep, u3::irrep>>{
                 {{4, 3}, {3, 4}, {3, 3}},
                 {{5, 2}, {2, 5}, {2, 2}},
                 {{4, 4}, {4, 4}, {4, 4}}})
        {
          auto ga = u3::gelfandBasis(a), gb = u3::gelfandBasis(b),
               gc = u3::gelfandBasis(c);
          auto idx = u3::expand_to_uncoupled(gc[0], ga, gb);
          jobs.push_back({u3::E23E12(ga, gb, idx), u3::Rho(a, b, c)});
        }
        {
          u3::irrep ir(14, 14);
          auto gs = u3::gelfandBasis(ir);
          for (int L : {2, 4, 6})
          {
            u3::physicalvector p(ir, L);
            auto cano = u3::expand_to_gelfand(L, gs);
            jobs.push_back({u3::Lprojection(gs, cano), p.kappa()});
          }
        }

        std::vector<Eigen::MatrixXd> serial(jobs.size()), parallel(jobs.size());
        for (size_t i = 0; i < jobs.size(); ++i)
        {
          test::require(jobs[i].mat.size() >= 10000 &&
                            jobs[i].mat.cols() > 5 * jobs[i].nullity,
                        "Parallel job crosses LOBPCG threshold");
          serial[i] = utils::null_space_krans(jobs[i].mat, jobs[i].nullity);
        }

#pragma omp parallel for schedule(dynamic)
        for (int i = 0; i < int(jobs.size()); ++i)
          parallel[i] = utils::null_space_krans(jobs[i].mat, jobs[i].nullity);

        for (size_t i = 0; i < jobs.size(); ++i)
        {
          test::near((parallel[i] - serial[i]).norm(), 0.0,
                     "Concurrent vs serial null_space_krans agreement", 1e-10,
                     0.0);
        }
      });
#endif

  u3::finalize();
  return suite.result();
}

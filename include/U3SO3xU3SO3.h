#ifndef U3LIB_U3SO3xU3SO3_H
#define U3LIB_U3SO3xU3SO3_H

#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

#include <Eigen/Dense>

#include "Definitions.h"
#ifdef TIME_WIGU3SO3
#include <chrono>
#endif

#include "U3basis.h"
#include "U3SO3_to_U3U2U1.h"
#include "U3U2xU3U2.h"

#include <Cache.h>
#include <Int.h>
#include <so3Coeffs/SO3_CGC.h>

namespace u3
{
  namespace detail
  {
    // Reusable scratch buffers for contract_u3so3_tucker (zero per-call heap
    // allocations across the triple loop in WigU3SO3 and across calls to
    // WigU3SO3_db::compute).
    struct U3SO3TuckerWorkspace
    {
      using RowMatXd =
          Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
      RowMatXd transA_rm, transB_rm, transC_rm;
      std::vector<size_t> bucket_offsets;
      std::vector<size_t> bucket_cursor;
      std::vector<size_t> bucket_indices;
      std::vector<double> ta_act, mb_act, tb_act, mc_act;
      Eigen::RowVectorXd wigU3U2U1;
    };

    // 3-mode Tucker GEMM contraction for U(3) -> SO(3) Wigner coefficients:
    //   coeffs(k1, k2, k3, r) =
    //     sum_{iA,iB,iC} T_A'(iA,k1) * T_B(iB,k2) * T_C(iC,k3)
    //                    * cgc(jj1,jj2,jj3,mm1,mm2,mm3) * canoCoeffs(gA,gB,gC; r)
    //
    // Indices in canoC are bucketed in a flat CSR array by mm3 = MLambdax2 so
    // only weight-conserving triples (mm1 + mm2 == mm3) are visited.
    // Contraction proceeds mode by mode:
    //   1. iC -> k3 (per (iA, iB), outer-product accumulation)
    //   2. iB -> k2 (per iA, dense GEMM TB_act^T * MC_act)
    //   3. iA -> k1 (once, dense GEMM TA_act^T * MB_act straight into coeffs)
    inline void contract_u3so3_tucker(
        int rhomax,
        const std::vector<u3::gelfand>& gArrA, const std::vector<int>& canoA,
        const Eigen::MatrixXd& transA,
        const std::vector<u3::gelfand>& gArrB, const std::vector<int>& canoB,
        const Eigen::MatrixXd& transB,
        const std::vector<u3::gelfand>& gArrC, const std::vector<int>& canoC,
        const Eigen::MatrixXd& transC,
        const WigU3U2_coeffs& canoCoeffs,
        U3SO3<coeffs_t>& coeffs,
        U3SO3TuckerWorkspace& ws,
        int n33A = 0, int n33B = 0, int n33C = 0,
        bool flip_mA = false, int phase_lam_plus_LA = 0)
    {
      using RowMatXd = U3SO3TuckerWorkspace::RowMatXd;
      using RowMatMap = Eigen::Map<RowMatXd>;
      using ConstRowMatMap = Eigen::Map<const RowMatXd>;

      const size_t KA = static_cast<size_t>(transA.cols());
      const size_t KB = static_cast<size_t>(transB.cols());
      const size_t KC = static_cast<size_t>(transC.cols());
      const size_t R  = static_cast<size_t>(rhomax);
      if (KA == 0 || KB == 0 || KC == 0 || R == 0 ||
          canoA.empty() || canoB.empty() || canoC.empty())
        return;

      auto& cgcs = utils::cgcs();

      ws.transA_rm = transA;
      ws.transB_rm = transB;
      ws.transC_rm = transC;

      // Flat CSR bucketing of canoC indices by mm3 = MLambdax2 (no nested vectors).
      int min_mm3 = gArrC[canoC[0]].MLambdax2();
      int max_mm3 = min_mm3;
      for (size_t iC = 1; iC < canoC.size(); ++iC)
      {
        const int mm3 = gArrC[canoC[iC]].MLambdax2();
        if (mm3 < min_mm3) min_mm3 = mm3;
        if (mm3 > max_mm3) max_mm3 = mm3;
      }
      const size_t n_buckets = static_cast<size_t>(max_mm3 - min_mm3 + 1);
      ws.bucket_offsets.assign(n_buckets + 1, 0);
      for (size_t iC = 0; iC < canoC.size(); ++iC)
      {
        const size_t b =
            static_cast<size_t>(gArrC[canoC[iC]].MLambdax2() - min_mm3);
        ++ws.bucket_offsets[b + 1];
      }
      for (size_t b = 0; b < n_buckets; ++b)
        ws.bucket_offsets[b + 1] += ws.bucket_offsets[b];
      ws.bucket_cursor.assign(ws.bucket_offsets.begin(),
                              ws.bucket_offsets.begin() + n_buckets);
      ws.bucket_indices.resize(canoC.size());
      for (size_t iC = 0; iC < canoC.size(); ++iC)
      {
        const size_t b =
            static_cast<size_t>(gArrC[canoC[iC]].MLambdax2() - min_mm3);
        ws.bucket_indices[ws.bucket_cursor[b]++] = iC;
      }

      const size_t kc_r    = KC * R;
      const size_t kb_kc_r = KB * kc_r;

      ws.ta_act.clear();
      ws.mb_act.clear();
      ws.wigU3U2U1.resize(static_cast<Eigen::Index>(R));
      size_t nA_act = 0;

      for (size_t iA = 0; iA < canoA.size(); ++iA)
      {
        const auto& gA = gArrA[canoA[iA]];
        const int jj1 = gA.Lambdax2();
        const int mm1 = flip_mA ? -gA.MLambdax2() : gA.MLambdax2();
        const int n12A = gA.n12() - n33A;
        const int n22A = gA.n22() - n33A;

        ws.tb_act.clear();
        ws.mc_act.clear();
        size_t nB_act = 0;

        for (size_t iB = 0; iB < canoB.size(); ++iB)
        {
          const auto& gB = gArrB[canoB[iB]];
          const int jj2 = gB.Lambdax2();
          const int mm2 = gB.MLambdax2();
          const int mm3 = mm1 + mm2;
          if (mm3 < min_mm3 || mm3 > max_mm3) continue;

          const size_t b = static_cast<size_t>(mm3 - min_mm3);
          const size_t b_beg = ws.bucket_offsets[b];
          const size_t b_end = ws.bucket_offsets[b + 1];
          if (b_beg == b_end) continue;

          const int n12B = gB.n12() - n33B;
          const int n22B = gB.n22() - n33B;
          const int jj_min = std::abs(jj1 - jj2);
          const int jj_max = jj1 + jj2;

          bool any_c = false;
          for (size_t bi = b_beg; bi < b_end; ++bi)
          {
            const size_t iC = ws.bucket_indices[bi];
            const auto& gC = gArrC[canoC[iC]];
            const int jj3 = gC.Lambdax2();
            if (jj3 < jj_min || jj3 > jj_max) continue;

            const auto acc = canoCoeffs.find_row(
                n12A, n22A, n12B, n22B, gC.n12() - n33C, gC.n22() - n33C);
            if (!acc.allowed) continue;

            const double cgc = cgcs.get({jj1, jj2, jj3, mm1, mm2, mm3});
            if (cgc == 0.0) continue;

            if (!any_c)
            {
              const size_t old_b = ws.tb_act.size();
              ws.tb_act.resize(old_b + KB);
              std::copy_n(ws.transB_rm.row(static_cast<Eigen::Index>(iB)).data(),
                          KB, ws.tb_act.data() + old_b);
              ws.mc_act.resize((nB_act + 1) * kc_r, 0.0);
              ++nB_act;
              any_c = true;
            }

            ws.wigU3U2U1 = canoCoeffs.get_row(acc) * cgc;
            RowMatMap(ws.mc_act.data() + (nB_act - 1) * kc_r, KC, R).noalias() +=
                ws.transC_rm.row(static_cast<Eigen::Index>(iC)).transpose() *
                ws.wigU3U2U1;
          }
        }

        if (nB_act > 0)
        {
          // Mode 2: contract iB -> k2 via one GEMM into row nA_act of mb_act.
          const double phase =
              (flip_mA && ((phase_lam_plus_LA + gA.n22()) % 2 != 0)) ? -1.0
                                                                     : 1.0;
          const size_t old_a = ws.ta_act.size();
          ws.ta_act.resize(old_a + KA);
          const double* a_src =
              ws.transA_rm.row(static_cast<Eigen::Index>(iA)).data();
          for (size_t k1 = 0; k1 < KA; ++k1)
            ws.ta_act[old_a + k1] = phase * a_src[k1];

          ws.mb_act.resize((nA_act + 1) * kb_kc_r);
          RowMatMap(ws.mb_act.data() + nA_act * kb_kc_r, KB, kc_r).noalias() =
              ConstRowMatMap(ws.tb_act.data(), nB_act, KB).transpose() *
              ConstRowMatMap(ws.mc_act.data(), nB_act, kc_r);
          ++nA_act;
        }
      }

      if (nA_act > 0)
      {
        // Mode 3: contract iA -> k1 via one GEMM directly into coeffs(k1,k2,k3,r).
        RowMatMap(&coeffs[0], KA, kb_kc_r).noalias() =
            ConstRowMatMap(ws.ta_act.data(), nA_act, KA).transpose() *
            ConstRowMatMap(ws.mb_act.data(), nA_act, kb_kc_r);
      }
    }
  } // namespace detail

  // Generate Wigner U3->SO(3) coefficients for multiple values of l1, l2, l3
  inline auto
  WigU3SO3(int rhomax, 
           const std::vector<u3::physicalvector>& pArrA,
           const std::vector<u3::physicalvector>& pArrB,
           const std::vector<u3::physicalvector>& pArrC)
  {
    auto& cgcs = utils::cgcs();
    auto& wigU3U2db = u3::wigU3U2db();

    // build Gelfand basis
    std::vector<u3::gelfand> gArrA = u3::gelfandBasis(pArrA[0].irr()),
                             gArrB = u3::gelfandBasis(pArrB[0].irr()),
                             gArrC = u3::gelfandBasis(pArrC[0].irr());

    // the U3xU2 table is keyed by the irrep triple only -- fetch it once for
    // the whole function and resolve rows locally
    auto canoCoeffsTable =
        wigU3U2db.get_coeffs(pArrA[0].irr(), pArrB[0].irr(), pArrC[0].irr());
    assert(canoCoeffsTable);

    // find transformation for physical states belong to the 3rd irrep
    std::vector<std::vector<int>> canoBasisC(pArrC.size());
    std::vector<Eigen::MatrixXd> transformationC(pArrC.size());
    for (int i = 0; i < pArrC.size(); i++)
      std::tie(canoBasisC[i], transformationC[i]) =
          u3::phys_to_cano(pArrC[i], pArrC[i].L(), gArrC);

    // arrays to store the results
    std::vector<U3SO3<coeffs_t>> coeffs;
    std::vector<std::tuple<int, int, int>> tArr;
    detail::U3SO3TuckerWorkspace tucker_ws;

#ifdef ADD_SU3LIB_PHASE_U3SO3
    // find transformation for physical states belong to the 1st irrep
    std::vector<std::vector<int>> canoBasisA(pArrA.size());
    std::vector<Eigen::MatrixXd> transformationA(pArrA.size());
    for (int i = 0; i < pArrA.size(); i++)
      std::tie(canoBasisA[i], transformationA[i]) =
          u3::phys_to_cano(pArrA[i], pArrA[i].L(), gArrA);

    int i, j, k;
    for (j = 0; j < pArrB.size(); j++)
    {
      auto LB = pArrB[j].L();
      auto KB = pArrB[j].kappa();
      auto [canoBasisB, transformationB] = u3::phys_to_cano_allM(pArrB[j], gArrB);

      for (i = 0; i < pArrA.size(); i++)
      {
        auto LA = pArrA[i].L();
        auto KA = pArrA[i].kappa();
        const auto& canoA = canoBasisA[i];
        const auto& transA = transformationA[i];

        for (k = 0; k < pArrC.size(); k++)
        {
          auto LC = pArrC[k].L();
          auto KC = pArrC[k].kappa();
          const auto& canoC = canoBasisC[k];
          const auto& transC = transformationC[k];

          if (std::fabs(LA - LB) <= LC && (LA + LB) >= LC)
          {
            tArr.emplace_back(i, j, k);

            U3SO3<coeffs_t> coeffs_temp(KA, KB, KC, rhomax);
            
            int mB = LC - LA;
            const auto& canoB = canoBasisB[LB - mB];
            const auto& transB = transformationB[LB - mB];

            double cgc1 =
                cgcs.get({2 * LA, 2 * LB, 2 * LC, 2 * LA, 2 * mB, 2 * LC});

            detail::contract_u3so3_tucker(
                rhomax, gArrA, canoA, transA, gArrB, canoB, transB,
                gArrC, canoC, transC, *canoCoeffsTable, coeffs_temp, tucker_ws);

            coeffs_temp /= cgc1;
            coeffs.push_back(coeffs_temp);
          }
        }
      }
    }
#else
    // find transformation for physical states belong to the 2nd irrep
    std::vector<std::vector<int>> canoBasisB(pArrB.size());
    std::vector<Eigen::MatrixXd> transformationB(pArrB.size());
    for (int i = 0; i < pArrB.size(); i++)
      std::tie(canoBasisB[i], transformationB[i]) =
          u3::phys_to_cano(pArrB[i], pArrB[i].L(), gArrB);

    int i, j, k;
    for (i = 0; i < pArrA.size(); i++)
    {
      auto LA = pArrA[i].L();
      auto KA = pArrA[i].kappa();

      std::vector<std::vector<int>> canoBasisA(1);
      std::vector<Eigen::MatrixXd> transformationA(1);
        std::tie(canoBasisA[0], transformationA[0]) =
          u3::phys_to_cano(pArrA[i], LA, gArrA);

      for (j = 0; j < pArrB.size(); j++)
      {
        auto LB = pArrB[j].L();
        auto KB = pArrB[j].kappa();

        for (k = 0; k < pArrC.size(); k++)
        {
          auto LC = pArrC[k].L();
          auto KC = pArrC[k].kappa();

          if (std::fabs(LA - LB) <= LC && (LA + LB) >= LC)
          {
            tArr.emplace_back(i, j, k);

            U3SO3<coeffs_t> coeffs_temp(KA, KB, KC, rhomax);

            int mA = LC - LB, mA_abs;
            if (mA >= 0) mA_abs = mA;
            else mA_abs = -mA;

            while ((LA - mA_abs + 1) > canoBasisA.size())
            {
              int m_new = LA - canoBasisA.size();
              std::vector<int> canoBasisA_new =
                  u3::expand_to_gelfand(m_new, gArrA);

              Eigen::MatrixXd transformationA_new = u3::lowerM(KA, 
                LA, m_new, gArrA, transformationA.back(), 
                canoBasisA.back(), canoBasisA_new);

              canoBasisA.push_back(canoBasisA_new);
              transformationA.push_back(transformationA_new);
            }

            double cgc1 =
                cgcs.get({2 * LA, 2 * LB, 2 * LC, 2 * mA, 2 * LB, 2 * LC});

            detail::contract_u3so3_tucker(
                rhomax, gArrA, canoBasisA[LA - mA_abs],
                transformationA[LA - mA_abs], gArrB, canoBasisB[j],
                transformationB[j], gArrC, canoBasisC[k], transformationC[k],
                *canoCoeffsTable, coeffs_temp, tucker_ws, pArrA[0].n33(),
                pArrB[0].n33(), pArrC[0].n33(), (mA < 0), pArrA[i].lam() + LA);

            coeffs_temp /= cgc1;
            coeffs.push_back(coeffs_temp);
          }
        }
      }
    }
#endif

    return std::make_pair(tArr, coeffs);
  }

  // Database of Wigner U3->SO(3) coefficients
  class WigU3SO3_db
  {
    // using key_type = std::array<uint8_t, 9>;
    using key_type = std::pair<uint64_t, uint8_t>;

    using value_type = coeffs_t;

#ifdef U3LIB_ENABLE_WIGU3SO3_CACHE
    utils::Cache<key_type, value_type> cache_;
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
    WigU3SO3_db() = default;
    WigU3SO3_db(const WigU3SO3_db&) = delete;
    WigU3SO3_db& operator=(const WigU3SO3_db&) = delete;

    // generate Wigner U3->SO(3) coefficients for specific l1, l2, l3
    static value_type compute(int rhomax, const u3::physicalvector& pA,
                              const u3::physicalvector& pB,
                              const u3::physicalvector& pC)
    {
#ifdef TIME_WIGU3SO3
      static std::chrono::duration<double> wigu3so3_time(0);
      static double wigu3so3_last_print = 0.0;
      auto start = std::chrono::high_resolution_clock::now();
#endif

      auto& cgcs = utils::cgcs();
      auto& wigU3U2db = u3::wigU3U2db();

      // build Gelfand basis
      std::vector<u3::gelfand> gArrA = u3::gelfandBasis(pA.irr()),
                               gArrB = u3::gelfandBasis(pB.irr()),
                               gArrC = u3::gelfandBasis(pC.irr());

      int LA = pA.L(), LB = pB.L(), LC = pC.L(), KA = pA.kappa(),
          KB = pB.kappa(), KC = pC.kappa();

      // The U3xU2 cache key is the irrep triple, constant for the whole
      // Gelfand loop nest below: fetch the coefficient table once and resolve
      // rows locally (no per-iteration concurrent-map visits).
      auto canoCoeffs =
          wigU3U2db.get_coeffs(pA.irr(), pB.irr(), pC.irr());
      assert(canoCoeffs);   // rhomax > 0 guaranteed by the caller

      // find transformation for the 3rd state
      auto [canoC, transC] = u3::phys_to_cano(pC, LC, gArrC);

      U3SO3<coeffs_t> coeffs(KA, KB, KC, rhomax);

#ifdef ADD_SU3LIB_PHASE_U3SO3
      // find transformation for the 1st state
      auto [canoA, transA] = u3::phys_to_cano(pA, LA, gArrA);

      // find transformation for the 2nd state
      int mB = LC - LA;
      auto [canoB, transB] = u3::phys_to_cano(pB, mB, gArrB);

      double cgc1 = cgcs.get({2 * LA, 2 * LB, 2 * LC, 2 * LA, 2 * mB, 2 * LC});
#else
      // find transformation for the 1st state
      int mA = LC - LB;
      auto [canoA, transA] = u3::phys_to_cano(pA, mA, gArrA);

      // find transformation for the 2nd state
      auto [canoB, transB] = u3::phys_to_cano(pB, LB, gArrB);

      double cgc1 = cgcs.get({2 * LA, 2 * LB, 2 * LC, 2 * mA, 2 * LB, 2 * LC});
#endif

      thread_local detail::U3SO3TuckerWorkspace tucker_ws;
      detail::contract_u3so3_tucker(
          rhomax, gArrA, canoA, transA, gArrB, canoB, transB,
          gArrC, canoC, transC, *canoCoeffs, coeffs, tucker_ws);

      for (size_t i = 0; i < coeffs.size(); i++)
      {
        if (std::fabs(coeffs[i]) < 1e-12) coeffs[i] = 0.0;
        else coeffs[i] /= cgc1;
      }

#ifdef TIME_WIGU3SO3
      auto end = std::chrono::high_resolution_clock::now();
      wigu3so3_time += end - start; // duration in seconds

      // Print occasionally
      if (wigu3so3_time.count() - wigu3so3_last_print >= 10.0)
      {
        std::cout << "Accumulated WigU3SO3 time: " << wigu3so3_time.count()
                  << " s\n";
        wigu3so3_last_print = wigu3so3_time.count();
      }
#endif

      return coeffs.data();
    }

  public:
    U3SO3<value_type> get_U3SO3(int lam1, int mu1, int l1, int lam2,
                                int mu2, int l2, int lam3, int mu3, int l3)
    {
      // normalized irreps:
      u3::irrep u3a(lam1, mu1), u3b(lam2, mu2), u3c(lam3, mu3);
      int rhomax = u3::Rho(u3a, u3b, u3c);
      u3::physicalvector pA(u3a, l1), pB(u3b, l2), pC(u3c, l3);

      if ((rhomax == 0) || (pA.kappa() == 0) || (pB.kappa() == 0) ||
          (pC.kappa() == 0) || (u2::mult(l1, l2, l3) == 0))
        return {};

#ifdef U3LIB_ENABLE_WIGU3SO3_CACHE
      std::array<utils::UInt8, 9> safe_key = {lam1, mu1,  l1,  lam2, mu2,
                                                  l2,   lam3, mu3, l3};

      uint64_t key_1 = 
        (uint64_t(safe_key[0]) << 56) | (uint64_t(safe_key[1]) << 48) |
        (uint64_t(safe_key[2]) << 40) | (uint64_t(safe_key[3]) << 32) |
        (uint64_t(safe_key[4]) << 24) | (uint64_t(safe_key[5]) << 16) |
        (uint64_t(safe_key[6]) << 8) | uint64_t(safe_key[7]);

      key_type key = {key_1, safe_key[8]};
      /*
      key_type key = {safe_key[0], safe_key[1], safe_key[2],
                      safe_key[3], safe_key[4], safe_key[5],
                      safe_key[6], safe_key[7], safe_key[8]};
      */
      auto producer = [rhomax, &pA, &pB, &pC](key_type)
      { return compute(rhomax, pA, pB, pC); };

      auto accessor = [](const auto& element) { *p_result_ = element.second; };

      cache_.visit(key, producer, accessor);
#else
      *p_result_ = compute(rhomax, pA, pB, pC);
#endif

      return {std::move(*p_result_), 
              static_cast<size_t>(pA.kappa()),
              static_cast<size_t>(pB.kappa()),
              static_cast<size_t>(pC.kappa()), 
              static_cast<size_t>(rhomax)};
    }

    value_type get(int lam1, int mu1, int l1, int lam2,
                   int mu2, int l2, int lam3, int mu3, int l3)
    {
      // normalized irreps:
      u3::irrep u3a(lam1, mu1), u3b(lam2, mu2), u3c(lam3, mu3);
      int rhomax = u3::Rho(u3a, u3b, u3c);
      u3::physicalvector pA(u3a, l1), pB(u3b, l2), pC(u3c, l3);

      if ((rhomax == 0) || (pA.kappa() == 0) || (pB.kappa() == 0) ||
          (pC.kappa() == 0) || (u2::mult(l1, l2, l3) == 0))
        return {};

#ifdef U3LIB_ENABLE_WIGU3SO3_CACHE
      std::array<utils::UInt8, 9> safe_key = {lam1, mu1,  l1,  lam2, mu2,
                                                  l2,   lam3, mu3, l3};

      uint64_t key_1 = 
        (uint64_t(safe_key[0]) << 56) | (uint64_t(safe_key[1]) << 48) |
        (uint64_t(safe_key[2]) << 40) | (uint64_t(safe_key[3]) << 32) |
        (uint64_t(safe_key[4]) << 24) | (uint64_t(safe_key[5]) << 16) |
        (uint64_t(safe_key[6]) << 8) | uint64_t(safe_key[7]);

      key_type key = {key_1, safe_key[8]};
      /*
      key_type key = {safe_key[0], safe_key[1], safe_key[2],
                      safe_key[3], safe_key[4], safe_key[5],
                      safe_key[6], safe_key[7], safe_key[8]};
      */
      auto producer = [rhomax, &pA, &pB, &pC](key_type)
      { return compute(rhomax, pA, pB, pC); };

      auto accessor = [](const auto& element) { *p_result_ = element.second; };

      cache_.visit(key, producer, accessor);
#else
      *p_result_ = compute(rhomax, pA, pB, pC);
#endif

      return *p_result_;
    }

    friend WigU3SO3_db& wigU3SO3db();

#ifdef U3LIB_ENABLE_WIGU3SO3_CACHE
    void clear() { cache_.clear(); }
#endif
  };

  inline WigU3SO3_db& wigU3SO3db()
  {
    static WigU3SO3_db wigU3SO3db;

    return wigU3SO3db;
  }

} // namespace u3

#endif

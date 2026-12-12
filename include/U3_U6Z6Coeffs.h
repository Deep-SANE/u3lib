#ifndef U3LIB_U3_U6Z6COEFFS_H
#define U3LIB_U3_U6Z6COEFFS_H

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <iostream>
#include <map>
#include <memory>
#include <span>
#include <vector>

#ifdef TIME_U3U6Z6
#include <chrono>
#endif

#include <Eigen/Dense>

#include "U3basis.h"
#include "U3U2xU3U2.h"
#include "internal/U3analytical.h"

#include <Cache.h>
#include <Int.h>
#include <SharedCoeffs.h>
#include <so3Coeffs/SO3_CGC.h>
#include <so3Coeffs/SO3_Racah.h>

namespace u3
{
  namespace detail
  {
    // Solve A X = B for the multiplicity part of a 6-recoupling coefficient (U(3)).
    // A holds every row of the multiplicity-resolved coupling coefficients
    // that the loops visit (not just the first mult of them): any mult rows
    // can be linearly dependent, and then a square solve returns noise. The
    // full system is overdetermined but consistent, so column-pivoting QR
    // solves it exactly; stop if A is rank-deficient or the residual is not
    // at round-off level.
    inline Eigen::MatrixXd solve_all_rows(const Eigen::MatrixXd& A,
                                          const Eigen::MatrixXd& B, int mult,
                                          const char* what)
    {
      Eigen::ColPivHouseholderQR<Eigen::MatrixXd> qr(A);
      qr.setThreshold(1e-10);
      if (qr.rank() < mult)
        throw std::runtime_error(std::string(what) +
            ": the coupling coefficients have rank " +
            std::to_string(qr.rank()) + " < multiplicity " +
            std::to_string(mult));
      Eigen::MatrixXd X = qr.solve(B);
      double residual = (A * X - B).cwiseAbs().maxCoeff();
      if (residual > 1e-9 * std::max(1.0, B.cwiseAbs().maxCoeff()))
        throw std::runtime_error(std::string(what) +
            ": inconsistent system, residual " + std::to_string(residual));
      return X;
    }

    // make room for row r in A and B (new rows of B start at zero)
    inline void reserve_row(Eigen::MatrixXd& A, Eigen::MatrixXd& B, int r)
    {
      if (r < A.rows()) return;
      const auto old_rows = B.rows();
      const auto rows = std::max<Eigen::Index>(2 * old_rows, r + 1);
      A.conservativeResize(rows, A.cols());
      B.conservativeResize(rows, B.cols());
      B.bottomRows(rows - old_rows).setZero();
    }

    // Closed-form U(3) U6 when one of the six irreps is SU(3)-scalar:
    //   A=0, B=0, C=0            -> +I_m (all m)
    //   AB=0 (m=1)               -> Phi_3(A*, C; BC) * sqrt(dim(BC)/(dim(A)*dim(C)))
    //   BC=0 (m=1)               -> Phi_3(A, B; AB)  * sqrt(dim(AB)/(dim(A)*dim(B)))
    //   ABC=0 (m=1)              -> +1
    inline bool
    try_u3u6_zero(const u3::irrep& A, const u3::irrep& B, const u3::irrep& ABC,
                  const u3::irrep& C, const u3::irrep& AB, int rAB, int rAB_C,
                  const u3::irrep& BC, int rBC, int rA_BC, U3U6<coeffs_t>& U)
    {
      if (is_scalar(A))
      {
        for (int r = 0; r < rAB_C; ++r) U(0, r, r, 0) = 1.0;
        return true;
      }
      if (is_scalar(B))
      {
        for (int r = 0; r < rAB_C; ++r) U(0, r, 0, r) = 1.0;
        return true;
      }
      if (is_scalar(C))
      {
        for (int r = 0; r < rAB; ++r) U(r, 0, 0, r) = 1.0;
        return true;
      }
      if (rAB == 1 && rAB_C == 1 && rBC == 1 && rA_BC == 1)
      {
        if (is_scalar(AB))
        {
          U[0] = phi3(A.conjugate(), C, BC) *
                 std::sqrt(static_cast<double>(BC.dim()) /
                           (static_cast<double>(A.dim()) *
                            static_cast<double>(C.dim())));
          return true;
        }
        if (is_scalar(BC))
        {
          U[0] = phi3(A, B, AB) *
                 std::sqrt(static_cast<double>(AB.dim()) /
                           (static_cast<double>(A.dim()) *
                            static_cast<double>(B.dim())));
          return true;
        }
        if (is_scalar(ABC))
        {
          U[0] = 1.0;
          return true;
        }
      }
      return false;
    }

    // Closed-form U(3) Z6 when one of the six irreps is SU(3)-scalar:
    //   B=0, C=0                 -> +I_m (all m)
    //   A=0 (m=1)                -> Phi_3(B, C; ABC)
    //   AB=0 (m=1)               -> +sqrt(dim(AC)/(dim(A)*dim(C)))
    //   AC=0 (m=1)               -> +sqrt(dim(AB)/(dim(A)*dim(B)))
    //   ABC=0 (m=1)              -> Phi_3(A, B; AB)
    // Note: A=0 with m > 1 is the interchange matrix Phi(B, C; ABC) itself
    // and is intentionally NOT intercepted here.
    inline bool
    try_u3z6_zero(const u3::irrep& B, const u3::irrep& A, const u3::irrep& ABC,
                  const u3::irrep& C, const u3::irrep& AB, int rAB, int rAB_C,
                  const u3::irrep& AC, int rAC, int rAC_B, U3Z6<coeffs_t>& Z)
    {
      if (is_scalar(B))
      {
        for (int r = 0; r < rAB_C; ++r) Z(0, r, r, 0) = 1.0;
        return true;
      }
      if (is_scalar(C))
      {
        for (int r = 0; r < rAB; ++r) Z(r, 0, 0, r) = 1.0;
        return true;
      }
      if (rAB == 1 && rAB_C == 1 && rAC == 1 && rAC_B == 1)
      {
        if (is_scalar(A))
        {
          Z[0] = phi3(B, C, ABC);
          return true;
        }
        if (is_scalar(AB))
        {
          Z[0] = std::sqrt(static_cast<double>(AC.dim()) /
                           (static_cast<double>(A.dim()) *
                            static_cast<double>(C.dim())));
          return true;
        }
        if (is_scalar(AC))
        {
          Z[0] = std::sqrt(static_cast<double>(AB.dim()) /
                           (static_cast<double>(A.dim()) *
                            static_cast<double>(B.dim())));
          return true;
        }
        if (is_scalar(ABC))
        {
          Z[0] = phi3(A, B, AB);
          return true;
        }
      }
      return false;
    }
  } // namespace detail

  // Input by users: u3A, u3B, u3ABC, u3C, u3AB, u3BC, all normalized
  inline auto
  U6(const u3::irrep& u3A, const std::vector<u3::gelfand>& gArrA,
     const u3::irrep& u3B, const std::vector<u3::gelfand>& gArrB,
     const u3::irrep& u3ABC, const std::vector<u3::gelfand>& gArrABC,
     const u3::irrep& u3C, const std::vector<u3::gelfand>& gArrC,
     const u3::irrep& u3AB, const std::vector<u3::gelfand>& gArrAB,
     int rhoABmax, int rhoAB_Cmax, const u3::irrep& u3BC,
     const std::vector<u3::gelfand>& gArrBC, int rhoBCmax, int rhoA_BCmax)
  {
#ifdef TIME_U3U6Z6
    static std::chrono::duration<double> u3u6_time(0);
    static double u3u6_last_print = 0.0;
    auto start = std::chrono::high_resolution_clock::now();
#endif

    auto& racahs = utils::racahs();
    auto& wigU3U2db = u3::wigU3U2db();

    {
      U3U6<coeffs_t> U_zero(rhoABmax, rhoAB_Cmax, rhoBCmax, rhoA_BCmax);
      if (detail::try_u3u6_zero(u3A, u3B, u3ABC, u3C, u3AB, rhoABmax,
                                rhoAB_Cmax, u3BC, rhoBCmax, rhoA_BCmax, U_zero))
        return U_zero;
    }

    // The four U3xU2 tables used below are keyed by irrep triples only:
    // fetch each once (one concurrent-map visit apiece) and resolve rows
    // locally in the loop nest.
    auto cA_BC = wigU3U2db.get_coeffs(u3A, u3BC, u3ABC);
    auto cAB   = wigU3U2db.get_coeffs(u3A, u3B, u3AB);
    auto cAB_C = wigU3U2db.get_coeffs(u3AB, u3C, u3ABC);
    auto cBC   = wigU3U2db.get_coeffs(u3B, u3C, u3BC);
    assert(cA_BC && cAB && cAB_C && cBC);   // rhomaxes > 0 per preconditions

    Eigen::MatrixXd A(rhoA_BCmax, rhoA_BCmax);
    const size_t n_cols = static_cast<size_t>(rhoABmax) *
                          static_cast<size_t>(rhoAB_Cmax) *
                          static_cast<size_t>(rhoBCmax);
    const size_t bc_cols =
        static_cast<size_t>(rhoAB_Cmax) * static_cast<size_t>(rhoBCmax);
    Eigen::MatrixXd B(rhoA_BCmax, static_cast<Eigen::Index>(n_cols));
    B.setZero();

    using RowMatXd =
        Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
    std::vector<double> ab_buf, mc_buf, b_row_buf(n_cols);

    int r = 0;
    for (int n12A = u3A.n13(); n12A >= u3A.n23(); n12A--)
    {
      for (int n22A = u3A.n23(); n22A >= u3A.n33(); n22A--)
      {
        auto accA_BC_acc = cA_BC->find_row(
            n12A, n22A, u3BC.n13(), u3BC.n23(), u3ABC.n13(), u3ABC.n23());
        if (!accA_BC_acc.allowed) continue;

        detail::reserve_row(A, B, r);
        A.row(r) = cA_BC->get_row(accA_BC_acc);

        ab_buf.clear();
        mc_buf.clear();
        size_t n_ab = 0;

        const int llA = n12A - n22A;
        const int ll = u3ABC.n13() - u3ABC.n23();
        const int llBC = u3BC.n13() - u3BC.n23();

        for (int n12B = u3B.n13(); n12B >= u3B.n23(); n12B--)
        {
          for (int n22B = u3B.n23(); n22B >= u3B.n33(); n22B--)
          {
            const int llB = n12B - n22B;
            for (int n12AB = u3AB.n13(); n12AB >= u3AB.n23(); n12AB--)
            {
              for (int n22AB = u3AB.n23(); n22AB >= u3AB.n33(); n22AB--)
              {
                auto accAB_acc = cAB->find_row(
                    n12A, n22A, n12B, n22B, n12AB, n22AB);
                if (!accAB_acc.allowed) continue;
                const auto accAB = cAB->get_row(accAB_acc);
                const int llAB = n12AB - n22AB;

                // Hoist accAB out of the C loop: accumulate M_C(rAB_C, rBC)
                // first, then contract across all (B, AB) pairs via one GEMM.
                bool any_c = false;

                for (int n12C = u3C.n13(); n12C >= u3C.n23(); n12C--)
                {
                  for (int n22C = u3C.n23(); n22C >= u3C.n33(); n22C--)
                  {
                    auto accAB_C_acc = cAB_C->find_row(
                        n12AB, n22AB, n12C, n22C,
                        u3ABC.n13(), u3ABC.n23());
                    if (!accAB_C_acc.allowed) continue;

                    auto accBC_acc = cBC->find_row(
                        n12B, n22B, n12C, n22C,
                        u3BC.n13(), u3BC.n23());
                    if (!accBC_acc.allowed) continue;

                    const int llC = n12C - n22C;
                    const double racah =
                        racahs.get({llA, llB, ll, llC, llAB, llBC});
                    if (racah == 0.0) continue;

                    if (!any_c)
                    {
                      const size_t old_ab = ab_buf.size();
                      ab_buf.resize(old_ab + static_cast<size_t>(rhoABmax));
                      for (int rAB = 0; rAB < rhoABmax; ++rAB)
                        ab_buf[old_ab + static_cast<size_t>(rAB)] = accAB(rAB);
                      mc_buf.resize((n_ab + 1) * bc_cols, 0.0);
                      ++n_ab;
                      any_c = true;
                    }

                    const auto accAB_C = cAB_C->get_row(accAB_C_acc);
                    const auto accBC = cBC->get_row(accBC_acc);
                    Eigen::Map<RowMatXd>(mc_buf.data() + (n_ab - 1) * bc_cols,
                                         rhoAB_Cmax, rhoBCmax)
                        .noalias() += (racah * accAB_C.transpose()) * accBC;
                  }
                }
              }
            }
          }
        }

        if (n_ab > 0)
        {
          Eigen::Map<RowMatXd>(b_row_buf.data(), rhoABmax,
                               static_cast<Eigen::Index>(bc_cols))
              .noalias() =
              Eigen::Map<const RowMatXd>(ab_buf.data(),
                                         static_cast<Eigen::Index>(n_ab),
                                         rhoABmax)
                  .transpose() *
              Eigen::Map<const RowMatXd>(mc_buf.data(),
                                         static_cast<Eigen::Index>(n_ab),
                                         static_cast<Eigen::Index>(bc_cols));
          B.row(r) = Eigen::Map<const Eigen::RowVectorXd>(
              b_row_buf.data(), static_cast<Eigen::Index>(n_cols));
        }
        r++;
      }
    }

    // std::cout << A << std::endl;
    // std::cout << B << std::endl;

    A.conservativeResize(r, A.cols());
    B.conservativeResize(r, B.cols());
    Eigen::MatrixXd X = detail::solve_all_rows(A, B, rhoA_BCmax, "u3::U6");

    // std::vector<double> U(rhoABmax * rhoAB_Cmax * rhoBCmax * rhoA_BCmax);
    U3U6<coeffs_t> U(rhoABmax, rhoAB_Cmax, rhoBCmax, rhoA_BCmax);

    for (int rAB = 0; rAB < rhoABmax; rAB++)
      for (int rAB_C = 0; rAB_C < rhoAB_Cmax; rAB_C++)
        for (int rBC = 0; rBC < rhoBCmax; rBC++)
        {
          int col = (rAB * rhoAB_Cmax + rAB_C) * rhoBCmax + rBC;

          for (int rA_BC = 0; rA_BC < rhoA_BCmax; rA_BC++)
          {
            /*
            if (std::fabs(X(rA_BC, col)) < 1e-14)
              X(rA_BC, col) = 0.0;

            U[((rAB * rhoAB_Cmax + rAB_C) * rhoBCmax + rBC) * rhoA_BCmax +
              rA_BC] = X(rA_BC, col);
            */
            U[col * rhoA_BCmax + rA_BC] = 
              (std::fabs(X(rA_BC, col)) < 1e-14) ? 0.0 : X(rA_BC, col);
          }
        }

#ifdef TIME_U3U6Z6
    auto end = std::chrono::high_resolution_clock::now();
    u3u6_time += end - start;  // duration in seconds

    // Print occasionally 
    if (u3u6_time.count() - u3u6_last_print >= 10.0) 
    {
        std::cout << "Accumulated U3U6 time: " << u3u6_time.count() << " s\n";
        u3u6_last_print = u3u6_time.count();
    }
#endif

    return U;
  }

  // Database of U6 coefficients
  class U3U6_db
  {
    // using key_type = std::array<uint8_t, 12>;
    using key_type = std::pair<uint64_t, uint32_t>;
    using value_type = coeffs_t;
    using cached_type = std::shared_ptr<const value_type>;
    using return_type = utils::SharedCoeffs;

#ifdef U3LIB_ENABLE_U3U6_CACHE
    utils::Cache<key_type, cached_type> cache_;
#endif

  public:
    static void initialize() { }
    static void finalize() { }
    static void initialize_thread() { }
    static void finalize_thread() { }

  private:
    // This class is a singleton, and cannot be instantiated directly:
    U3U6_db() = default;
    U3U6_db(const U3U6_db&) = delete;
    U3U6_db& operator=(const U3U6_db&) = delete;

    static cached_type compute(
      const u3::irrep& u3A, const u3::irrep& u3B, 
      const u3::irrep& u3ABC, const u3::irrep& u3C,
      const u3::irrep& u3AB, int rhoABmax, int rhoAB_Cmax,
      const u3::irrep& u3BC, int rhoBCmax, int rhoA_BCmax)
    {
      // U6 fetches WigU3U2 tables directly and never reads the Gelfand bases.
      static const std::vector<u3::gelfand> empty_g;
      return std::make_shared<const value_type>(
          U6(u3A, empty_g, u3B, empty_g, u3ABC, empty_g, u3C, empty_g,
             u3AB, empty_g, rhoABmax, rhoAB_Cmax,
             u3BC, empty_g, rhoBCmax, rhoA_BCmax).data());
    }

  public:
    // pass by references to avoid copies
    U3U6<return_type> get_U3U6(
      const u3::irrep& u3A, const u3::irrep& u3B, 
      const u3::irrep& u3ABC, const u3::irrep& u3C,
      const u3::irrep& u3AB, int rhoABmax, int rhoAB_Cmax,
      const u3::irrep& u3BC, int rhoBCmax, int rhoA_BCmax)
    {
      auto coeffs = get(u3A, u3B, u3ABC, u3C, u3AB, rhoABmax, rhoAB_Cmax,
                                              u3BC, rhoBCmax, rhoA_BCmax);

      return {std::move(coeffs),
              static_cast<size_t>(rhoABmax),
              static_cast<size_t>(rhoAB_Cmax),
              static_cast<size_t>(rhoBCmax),
              static_cast<size_t>(rhoA_BCmax)};
    }

    // pass by values to normalize irreps (defined after U3Z6_db so m > 1
    // reversal can fetch cached interchange matrices Phi = Z6(A=0)).
    inline return_type get(u3::irrep u3A, u3::irrep u3B, u3::irrep u3ABC,
                           u3::irrep u3C, u3::irrep u3AB, int rhoABmax,
                           int rhoAB_Cmax, u3::irrep u3BC, int rhoBCmax,
                           int rhoA_BCmax);

    // TO BE REMOVED IN THE FUTURE:
    value_type get(
      int n13a, int n23a, int n33a, int n13b, int n23b, int n33b, 
      int n13abc, int n23abc, int n33abc, int n13c, int n23c, int n33c, 
      int n13ab, int n23ab, int n33ab, int n13bc, int n23bc, int n33bc)
    {
      u3::irrep u3A(n13a - n33a, n23a - n33a, 0), 
                u3B(n13b - n33b, n23b - n33b, 0), 
                u3C(n13c - n33c, n23c - n33c, 0), 
                u3AB(n13ab - n33ab, n23ab - n33ab, 0), 
                u3BC(n13bc - n33bc, n23bc - n33bc, 0), 
                u3ABC(n13abc - n33abc, n23abc - n33abc, 0);

      int rhoABmax = Rho(u3A,u3B,u3AB), rhoAB_Cmax = Rho(u3AB,u3C,u3ABC),
          rhoBCmax = Rho(u3B,u3C,u3BC), rhoA_BCmax = Rho(u3A,u3BC,u3ABC);

      auto res = get(u3A, u3B, u3ABC, u3C, u3AB, rhoABmax, rhoAB_Cmax,
                     u3BC, rhoBCmax, rhoA_BCmax);
      return value_type(res.begin(), res.end());
    }
  
    friend U3U6_db& u3u6db();

#ifdef U3LIB_ENABLE_U3U6_CACHE
    void clear() { cache_.clear(); }
#else
    void clear() { }
#endif
  };

  inline U3U6_db& u3u6db()
  {
    static U3U6_db u3u6db;

    return u3u6db; 
  }

  // Input by users: u3B, u3A, u3ABC, u3C, u3AB, u3AC
  inline auto
  Z6(const u3::irrep& u3B, const std::vector<u3::gelfand>& gArrB,
     const u3::irrep& u3A, const std::vector<u3::gelfand>& gArrA,
     const u3::irrep& u3ABC, const std::vector<u3::gelfand>& gArrABC,
     const u3::irrep& u3C, const std::vector<u3::gelfand>& gArrC,
     const u3::irrep& u3AB, const std::vector<u3::gelfand>& gArrAB,
     int rhoABmax, int rhoAB_Cmax, const u3::irrep& u3AC,
     const std::vector<u3::gelfand>& gArrAC, int rhoACmax, int rhoAC_Bmax)
  {
#ifdef TIME_U3U6Z6
    static std::chrono::duration<double> u3z6_time(0);
    static double u3z6_last_print = 0.0;
    auto start = std::chrono::high_resolution_clock::now();
#endif

    auto& racahs = utils::racahs();
    auto& wigU3U2db = u3::wigU3U2db();

    {
      U3Z6<coeffs_t> Z_zero(rhoABmax, rhoAB_Cmax, rhoACmax, rhoAC_Bmax);
      if (detail::try_u3z6_zero(u3B, u3A, u3ABC, u3C, u3AB, rhoABmax,
                                rhoAB_Cmax, u3AC, rhoACmax, rhoAC_Bmax, Z_zero))
        return Z_zero;
    }

    // Fetch the four U3xU2 tables once (irrep-triple keys), resolve rows
    // locally in the loop nest (see U6 above).
    auto cAC_B = wigU3U2db.get_coeffs(u3AC, u3B, u3ABC);
    auto cAB   = wigU3U2db.get_coeffs(u3A, u3B, u3AB);
    auto cAB_C = wigU3U2db.get_coeffs(u3AB, u3C, u3ABC);
    auto cAC   = wigU3U2db.get_coeffs(u3A, u3C, u3AC);
    assert(cAC_B && cAB && cAB_C && cAC);   // rhomaxes > 0 per preconditions

    Eigen::MatrixXd A(rhoAC_Bmax, rhoAC_Bmax);
    const size_t n_cols = static_cast<size_t>(rhoABmax) *
                          static_cast<size_t>(rhoAB_Cmax) *
                          static_cast<size_t>(rhoACmax);
    const size_t ac_cols =
        static_cast<size_t>(rhoAB_Cmax) * static_cast<size_t>(rhoACmax);
    Eigen::MatrixXd B(rhoAC_Bmax, static_cast<Eigen::Index>(n_cols));
    B.setZero();

    using RowMatXd =
        Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
    std::vector<double> ab_buf, mc_buf, b_row_buf(n_cols);

    int r = 0;
    for (int n12B = u3B.n13(); n12B >= u3B.n23(); n12B--)
    {
      for (int n22B = u3B.n23(); n22B >= u3B.n33(); n22B--)
      {
        auto accAC_B_acc = cAC_B->find_row(
            u3AC.n13(), u3AC.n23(), n12B, n22B, u3ABC.n13(), u3ABC.n23());
        if (!accAC_B_acc.allowed) continue;

        detail::reserve_row(A, B, r);
        A.row(r) = cAC_B->get_row(accAC_B_acc);

        ab_buf.clear();
        mc_buf.clear();
        size_t n_ab = 0;

        const int llB = n12B - n22B;
        const int ll = u3ABC.n13() - u3ABC.n23();
        const int llAC = u3AC.n13() - u3AC.n23();

        for (int n12A = u3A.n13(); n12A >= u3A.n23(); n12A--)
        {
          for (int n22A = u3A.n23(); n22A >= u3A.n33(); n22A--)
          {
            const int llA = n12A - n22A;
            for (int n12AB = u3AB.n13(); n12AB >= u3AB.n23(); n12AB--)
            {
              for (int n22AB = u3AB.n23(); n22AB >= u3AB.n33(); n22AB--)
              {
                auto accAB_acc = cAB->find_row(
                    n12A, n22A, n12B, n22B, n12AB, n22AB);
                if (!accAB_acc.allowed) continue;
                const auto accAB = cAB->get_row(accAB_acc);
                const int llAB = n12AB - n22AB;
                const double phase =
                    ((llA + ll - llAB - llAC) % 4 == 0) ? 1.0 : -1.0;

                // Hoist accAB out of the C loop: accumulate M_C(rAB_C, rAC)
                // first, then contract across all (A, AB) pairs via one GEMM.
                bool any_c = false;

                for (int n12C = u3C.n13(); n12C >= u3C.n23(); n12C--)
                {
                  for (int n22C = u3C.n23(); n22C >= u3C.n33(); n22C--)
                  {
                    auto accAB_C_acc = cAB_C->find_row(
                        n12AB, n22AB, n12C, n22C,
                        u3ABC.n13(), u3ABC.n23());
                    if (!accAB_C_acc.allowed) continue;

                    auto accAC_acc = cAC->find_row(
                        n12A, n22A, n12C, n22C,
                        u3AC.n13(), u3AC.n23());
                    if (!accAC_acc.allowed) continue;

                    const int llC = n12C - n22C;
                    const double scale =
                        phase * racahs.get({llB, llA, ll, llC, llAB, llAC});
                    if (scale == 0.0) continue;

                    if (!any_c)
                    {
                      const size_t old_ab = ab_buf.size();
                      ab_buf.resize(old_ab + static_cast<size_t>(rhoABmax));
                      for (int rAB = 0; rAB < rhoABmax; ++rAB)
                        ab_buf[old_ab + static_cast<size_t>(rAB)] = accAB(rAB);
                      mc_buf.resize((n_ab + 1) * ac_cols, 0.0);
                      ++n_ab;
                      any_c = true;
                    }

                    const auto accAB_C = cAB_C->get_row(accAB_C_acc);
                    const auto accAC = cAC->get_row(accAC_acc);
                    Eigen::Map<RowMatXd>(mc_buf.data() + (n_ab - 1) * ac_cols,
                                         rhoAB_Cmax, rhoACmax)
                        .noalias() += (scale * accAB_C.transpose()) * accAC;
                  }
                }
              }
            }
          }
        }

        if (n_ab > 0)
        {
          Eigen::Map<RowMatXd>(b_row_buf.data(), rhoABmax,
                               static_cast<Eigen::Index>(ac_cols))
              .noalias() =
              Eigen::Map<const RowMatXd>(ab_buf.data(),
                                         static_cast<Eigen::Index>(n_ab),
                                         rhoABmax)
                  .transpose() *
              Eigen::Map<const RowMatXd>(mc_buf.data(),
                                         static_cast<Eigen::Index>(n_ab),
                                         static_cast<Eigen::Index>(ac_cols));
          B.row(r) = Eigen::Map<const Eigen::RowVectorXd>(
              b_row_buf.data(), static_cast<Eigen::Index>(n_cols));
        }
        r++;
      }
    }

    // std::cout << A << std::endl;
    // std::cout << B << std::endl;

    A.conservativeResize(r, A.cols());
    B.conservativeResize(r, B.cols());
    Eigen::MatrixXd X = detail::solve_all_rows(A, B, rhoAC_Bmax, "u3::Z6");

    // std::vector<double> Z(rhoABmax * rhoAB_Cmax * rhoACmax * rhoAC_Bmax);
    U3Z6<coeffs_t> Z(rhoABmax, rhoAB_Cmax, rhoACmax, rhoAC_Bmax);

    for (int rAB = 0; rAB < rhoABmax; rAB++)
      for (int rAB_C = 0; rAB_C < rhoAB_Cmax; rAB_C++)
        for (int rAC = 0; rAC < rhoACmax; rAC++)
        {
          int col = (rAB * rhoAB_Cmax + rAB_C) * rhoACmax + rAC;
          for (int rAC_B = 0; rAC_B < rhoAC_Bmax; rAC_B++)
          {
            /*
            if (std::fabs(X(rAC_B, col)) < 1e-14)
              X(rAC_B, col) = 0.0;

            Z[((rAB * rhoAB_Cmax + rAB_C) * rhoACmax + rAC) * rhoAC_Bmax +
              rAC_B] = X(rAC_B, col);
            */
            Z[col * rhoAC_Bmax + rAC_B] =
              (std::fabs(X(rAC_B, col)) < 1e-14) ? 0.0 : X(rAC_B, col);
          }
        }

#ifdef TIME_U3U6Z6
    auto end = std::chrono::high_resolution_clock::now();
    u3z6_time += end - start;  // duration in seconds

    // Print occasionally 
    if (u3z6_time.count() - u3z6_last_print >= 10.0) 
    {
        std::cout << "Accumulated U3Z6 time: " << u3z6_time.count() << " s\n";
        u3z6_last_print = u3z6_time.count();
    }
#endif

    return Z;
  }

  // Database of Z6 coefficients
  class U3Z6_db
  {
    // using key_type = std::array<uint8_t, 12>;
    using key_type = std::pair<uint64_t, uint32_t>;
    using value_type = coeffs_t;
    using cached_type = std::shared_ptr<const value_type>;
    using return_type = utils::SharedCoeffs;

#ifdef U3LIB_ENABLE_U3Z6_CACHE
    utils::Cache<key_type, cached_type> cache_;
#endif

  public:
    static void initialize() { }
    static void finalize() { }
    static void initialize_thread() { }
    static void finalize_thread() { }

  private:
    // This class is a singleton, and cannot be instantiated directly:
    U3Z6_db() = default;
    U3Z6_db(const U3Z6_db&) = delete;
    U3Z6_db& operator=(const U3Z6_db&) = delete;

    static cached_type compute(
      const u3::irrep& u3B, const u3::irrep& u3A, 
      const u3::irrep& u3ABC, const u3::irrep& u3C,
      const u3::irrep& u3AB, int rhoABmax, int rhoAB_Cmax,
      const u3::irrep& u3AC, int rhoACmax, int rhoAC_Bmax)
    {
      // Z6 fetches WigU3U2 tables directly and never reads the Gelfand bases.
      static const std::vector<u3::gelfand> empty_g;
      return std::make_shared<const value_type>(
          Z6(u3B, empty_g, u3A, empty_g, u3ABC, empty_g, u3C, empty_g,
             u3AB, empty_g, rhoABmax, rhoAB_Cmax,
             u3AC, empty_g, rhoACmax, rhoAC_Bmax).data());
    }

  public:
    // pass by references to avoid copies
    U3Z6<return_type> get_U3Z6(
      const u3::irrep& u3B, const u3::irrep& u3A, 
      const u3::irrep& u3ABC, const u3::irrep& u3C,
      const u3::irrep& u3AB, int rhoABmax, int rhoAB_Cmax,
      const u3::irrep& u3AC, int rhoACmax, int rhoAC_Bmax)
    {
      auto coeffs = get(u3B, u3A, u3ABC, u3C, u3AB, rhoABmax, rhoAB_Cmax,
                                              u3AC, rhoACmax, rhoAC_Bmax);

      return {std::move(coeffs),
              static_cast<size_t>(rhoABmax),
              static_cast<size_t>(rhoAB_Cmax),
              static_cast<size_t>(rhoACmax),
              static_cast<size_t>(rhoAC_Bmax)};
    }

    // pass by values to normalize irreps
    return_type get(u3::irrep u3B, u3::irrep u3A, u3::irrep u3ABC, u3::irrep u3C,
                    u3::irrep u3AB, int rhoABmax, int rhoAB_Cmax,
                    u3::irrep u3AC, int rhoACmax, int rhoAC_Bmax)
    {
      if (rhoABmax == 0 || rhoAB_Cmax == 0 || rhoACmax == 0 || rhoAC_Bmax == 0)
        return {};

      u3A.normalize();
      u3B.normalize();
      u3C.normalize();
      u3AB.normalize();
      u3AC.normalize();
      u3ABC.normalize();

      assert(rhoABmax == Rho(u3A,u3B,u3AB)); 
      assert(rhoAB_Cmax == Rho(u3AB,u3C,u3ABC));
      assert(rhoACmax == Rho(u3A,u3C,u3AC)); 
      assert(rhoAC_Bmax == Rho(u3AC,u3B,u3ABC));

      // Single-zero analytical closed forms (all except A=0 with m > 1, which
      // is the interchange matrix Phi(B, C; ABC) itself).
      if (detail::is_scalar(u3B) || detail::is_scalar(u3C) ||
          detail::is_scalar(u3A) || detail::is_scalar(u3AB) ||
          detail::is_scalar(u3AC) || detail::is_scalar(u3ABC))
      {
        U3Z6<coeffs_t> Z_zero(rhoABmax, rhoAB_Cmax, rhoACmax, rhoAC_Bmax);
        if (detail::try_u3z6_zero(u3B, u3A, u3ABC, u3C, u3AB, rhoABmax,
                                  rhoAB_Cmax, u3AC, rhoACmax, rhoAC_Bmax,
                                  Z_zero))
          return return_type(value_type(Z_zero.data()));
      }

      // Unify Z6 into U6 for all non-scalar A (valid for all multiplicities):
      //   Z6(B,A,ABC,C;AB,AC) = Phi(A,B;AB) * U6(B,A,ABC,C;AB,AC) * Phi(B,AC;ABC).
      // For m=1 on (AB, AC_B), return U6 directly (zero-copy when sgn > 0) or negated.
      // For m > 1 on AB or AC_B, compute from U6 + Phi on miss and cache the
      // transformed block so repeated cache hits are O(1) zero-copy.
      if (!detail::is_scalar(u3A))
      {
        if (rhoABmax == 1 && rhoAC_Bmax == 1)
        {
          auto u6_sc = u3u6db().get(u3B, u3A, u3ABC, u3C, u3AB, rhoABmax,
                                    rhoAB_Cmax, u3AC, rhoACmax, rhoAC_Bmax);
          const double sgn =
              detail::phi3(u3A, u3B, u3AB) * detail::phi3(u3B, u3AC, u3ABC);
          if (sgn >= 0.0)
            return u6_sc;
          value_type neg(u6_sc.size());
          for (size_t i = 0; i < u6_sc.size(); ++i) neg[i] = -u6_sc[i];
          return return_type(std::move(neg));
        }
        auto compute_from_u6 = [&]() -> cached_type
        {
          auto u6_sc = u3u6db().get(u3B, u3A, u3ABC, u3C, u3AB, rhoABmax,
                                    rhoAB_Cmax, u3AC, rhoACmax, rhoAC_Bmax);
          const U3U6<std::span<const double>> u6(
              u6_sc, static_cast<size_t>(rhoABmax),
              static_cast<size_t>(rhoAB_Cmax), static_cast<size_t>(rhoACmax),
              static_cast<size_t>(rhoAC_Bmax));
          const u3::irrep z3(0, 0);
          return_type pAB_sc =
              (rhoABmax == 1)
                  ? return_type(value_type{detail::phi3(u3A, u3B, u3AB)})
                  : get(u3A, z3, u3AB, u3B, u3A, 1, rhoABmax, u3B, 1, rhoABmax);
          return_type pBAC_sc =
              (rhoAC_Bmax == 1)
                  ? return_type(value_type{detail::phi3(u3B, u3AC, u3ABC)})
                  : get(u3B, z3, u3ABC, u3AC, u3B, 1, rhoAC_Bmax, u3AC, 1,
                        rhoAC_Bmax);

          U3Z6<coeffs_t> out(rhoABmax, rhoAB_Cmax, rhoACmax, rhoAC_Bmax);
          for (int a = 0; a < rhoABmax; ++a)
            for (int b = 0; b < rhoAB_Cmax; ++b)
              for (int c = 0; c < rhoACmax; ++c)
                for (int d = 0; d < rhoAC_Bmax; ++d)
                {
                  double val = 0.0;
                  for (int ap = 0; ap < rhoABmax; ++ap)
                  {
                    const double pa =
                        pAB_sc[static_cast<size_t>(a) * rhoABmax + ap];
                    if (pa == 0.0) continue;
                    for (int dp = 0; dp < rhoAC_Bmax; ++dp)
                      val += pa * u6(ap, b, c, dp) *
                             pBAC_sc[static_cast<size_t>(dp) * rhoAC_Bmax + d];
                  }
                  out(a, b, c, d) = (std::fabs(val) < 1e-14) ? 0.0 : val;
                }
          return std::make_shared<const value_type>(out.data());
        };

#ifdef U3LIB_ENABLE_U3Z6_CACHE
        std::array<utils::UInt8, 12> sk = {
            u3B.n13(), u3B.n23(), u3A.n13(), u3A.n23(),
            u3ABC.n13(), u3ABC.n23(), u3C.n13(), u3C.n23(),
            u3AB.n13(), u3AB.n23(), u3AC.n13(), u3AC.n23()};
        uint64_t k1 =
            (uint64_t(sk[0]) << 56) | (uint64_t(sk[1]) << 48) |
            (uint64_t(sk[2]) << 40) | (uint64_t(sk[3]) << 32) |
            (uint64_t(sk[4]) << 24) | (uint64_t(sk[5]) << 16) |
            (uint64_t(sk[6]) << 8) | uint64_t(sk[7]);
        uint32_t k2 =
            (uint32_t(sk[8]) << 24) | (uint32_t(sk[9]) << 16) |
            (uint32_t(sk[10]) << 8) | uint32_t(sk[11]);
        key_type key = {k1, k2};
        cached_type ptr;
        auto producer = [&compute_from_u6](key_type)
        { return compute_from_u6(); };
        auto accessor = [&ptr](const auto& element) { ptr = element.second; };
        cache_.visit(key, producer, accessor);
        return return_type(std::move(ptr));
#else
        return return_type(compute_from_u6());
#endif
      }

      // Remaining case: A == 0 with m > 1, the m x m interchange matrix
      // Phi(B, C; ABC) = Z6(B, 0, ABC, C; B, C). Transpose symmetry swaps B <-> C.
      const bool swap_bc = (detail::pack_su3(u3C) < detail::pack_su3(u3B));
      const u3::irrep& B_c = swap_bc ? u3C : u3B;
      const u3::irrep& C_c = swap_bc ? u3B : u3C;
      const int m = rhoAB_Cmax;

#ifdef U3LIB_ENABLE_U3Z6_CACHE
      std::array<utils::UInt8, 12> safe_key = {
        B_c.n13(), B_c.n23(), u3A.n13(), u3A.n23(),
        u3ABC.n13(), u3ABC.n23(), C_c.n13(), C_c.n23(),
        B_c.n13(), B_c.n23(), C_c.n13(), C_c.n23()};

      uint64_t key_1 = 
        (uint64_t(safe_key[0]) << 56) | (uint64_t(safe_key[1]) << 48) |
        (uint64_t(safe_key[2]) << 40) | (uint64_t(safe_key[3]) << 32) |
        (uint64_t(safe_key[4]) << 24) | (uint64_t(safe_key[5]) << 16) |
        (uint64_t(safe_key[6]) << 8) | uint64_t(safe_key[7]);

      uint32_t key_2 = 
        (uint32_t(safe_key[8]) << 24) | (uint32_t(safe_key[9]) << 16) |
        (uint32_t(safe_key[10]) << 8) | uint32_t(safe_key[11]);

      key_type key = {key_1, key_2};
      auto producer = [&B_c, &u3A, &u3ABC, &C_c, m](key_type)
      {
        return compute(B_c, u3A, u3ABC, C_c, B_c, 1, m, C_c, 1, m);
      };

      cached_type ptr;
      auto accessor = [&ptr](const auto& element) { ptr = element.second; };
      cache_.visit(key, producer, accessor);
#else
      cached_type ptr = compute(B_c, u3A, u3ABC, C_c, B_c, 1, m, C_c, 1, m);
#endif
      if (!swap_bc) return return_type(std::move(ptr));
      const auto& res = *ptr;
      value_type tr(res.size());
      for (int i = 0; i < m; ++i)
        for (int j = 0; j < m; ++j)
          tr[static_cast<size_t>(i) * m + j] =
              res[static_cast<size_t>(j) * m + i];
      return return_type(std::move(tr));
    }

    // TO BE REMOVED IN THE FUTURE:
    value_type get(
      int n13b, int n23b, int n33b, int n13a, int n23a, int n33a,
      int n13abc, int n23abc, int n33abc, int n13c, int n23c, int n33c, 
      int n13ab, int n23ab, int n33ab, int n13ac, int n23ac, int n33ac)
    {
      u3::irrep u3A(n13a - n33a, n23a - n33a, 0), 
                u3B(n13b - n33b, n23b - n33b, 0), 
                u3C(n13c - n33c, n23c - n33c, 0), 
                u3AB(n13ab - n33ab, n23ab - n33ab, 0), 
                u3AC(n13ac - n33ac, n23ac - n33ac, 0), 
                u3ABC(n13abc - n33abc, n23abc - n33abc, 0);

      int rhoABmax = Rho(u3A,u3B,u3AB), rhoAB_Cmax = Rho(u3AB,u3C,u3ABC),
          rhoACmax = Rho(u3A,u3C,u3AC), rhoAC_Bmax = Rho(u3AC,u3B,u3ABC);

      auto res = get(u3B, u3A, u3ABC, u3C, u3AB, rhoABmax, rhoAB_Cmax,
                     u3AC, rhoACmax, rhoAC_Bmax);
      return value_type(res.begin(), res.end());
    }

    friend U3Z6_db& u3z6db();

#ifdef U3LIB_ENABLE_U3Z6_CACHE
    void clear() { cache_.clear(); }
#else
    void clear() { }
#endif
  };

  inline U3Z6_db& u3z6db()
  {
    static U3Z6_db u3z6db;

    return u3z6db;
  }

  inline U3U6_db::return_type
  U3U6_db::get(u3::irrep u3A, u3::irrep u3B, u3::irrep u3ABC, u3::irrep u3C,
               u3::irrep u3AB, int rhoABmax, int rhoAB_Cmax, u3::irrep u3BC,
               int rhoBCmax, int rhoA_BCmax)
  {
    if (rhoABmax == 0 || rhoAB_Cmax == 0 || rhoBCmax == 0 || rhoA_BCmax == 0)
      return {};

    u3A.normalize();
    u3B.normalize();
    u3C.normalize();
    u3AB.normalize();
    u3BC.normalize();
    u3ABC.normalize();

    assert(rhoABmax == Rho(u3A, u3B, u3AB));
    assert(rhoAB_Cmax == Rho(u3AB, u3C, u3ABC));
    assert(rhoBCmax == Rho(u3B, u3C, u3BC));
    assert(rhoA_BCmax == Rho(u3A, u3BC, u3ABC));

    // Bypass cache for all six single-zero closed forms.
    if (detail::is_scalar(u3A) || detail::is_scalar(u3B) ||
        detail::is_scalar(u3C) || detail::is_scalar(u3AB) ||
        detail::is_scalar(u3BC) || detail::is_scalar(u3ABC))
    {
      U3U6<coeffs_t> U_zero(rhoABmax, rhoAB_Cmax, rhoBCmax, rhoA_BCmax);
      if (detail::try_u3u6_zero(u3A, u3B, u3ABC, u3C, u3AB, rhoABmax,
                                rhoAB_Cmax, u3BC, rhoBCmax, rhoA_BCmax, U_zero))
        return return_type(value_type(U_zero.data()));
    }

    auto make_key = [](const u3::irrep& A, const u3::irrep& B,
                       const u3::irrep& ABC, const u3::irrep& C,
                       const u3::irrep& AB, const u3::irrep& BC) -> key_type
    {
      std::array<utils::UInt8, 12> sk = {
          A.n13(), A.n23(), B.n13(), B.n23(), ABC.n13(), ABC.n23(),
          C.n13(), C.n23(), AB.n13(), AB.n23(), BC.n13(), BC.n23()};
      uint64_t k1 =
          (uint64_t(sk[0]) << 56) | (uint64_t(sk[1]) << 48) |
          (uint64_t(sk[2]) << 40) | (uint64_t(sk[3]) << 32) |
          (uint64_t(sk[4]) << 24) | (uint64_t(sk[5]) << 16) |
          (uint64_t(sk[6]) << 8) | uint64_t(sk[7]);
      uint32_t k2 =
          (uint32_t(sk[8]) << 24) | (uint32_t(sk[9]) << 16) |
          (uint32_t(sk[10]) << 8) | uint32_t(sk[11]);
      return {k1, k2};
    };

    const bool all_m1 = (rhoABmax == 1 && rhoAB_Cmax == 1 && rhoBCmax == 1 &&
                         rhoA_BCmax == 1);

    if (all_m1)
    {
      // All 6 irreps are non-scalar here (all 6 single-zero m=1 cases returned
      // above). Canonicalize under the 48-fold tetrahedral + conjugation group,
      // choosing the representative with largest dim(BC) and dim(ABC).
      const std::array<u3::irrep, 6> orig = {u3A, u3B, u3ABC, u3C, u3AB, u3BC};
      const auto res = detail::canonicalize_u6_48(
          orig, detail::pack_su3,
          [](const u3::irrep& r) { return ((r.lam() + r.mu()) & 1) != 0; },
          [](const u3::irrep&) { return false; });
      const auto& cn = res.canon;

      cached_type cached;
#ifdef U3LIB_ENABLE_U3U6_CACHE
      const key_type key =
          make_key(cn[0], cn[1], cn[2], cn[3], cn[4], cn[5]);
      auto producer = [&cn](key_type)
      {
        return compute(cn[0], cn[1], cn[2], cn[3], cn[4], 1, 1, cn[5], 1, 1);
      };
      auto accessor = [&cached](const auto& element)
      { cached = element.second; };
      cache_.visit(key, producer, accessor);
#else
      cached = compute(cn[0], cn[1], cn[2], cn[3], cn[4], 1, 1, cn[5], 1, 1);
#endif
      if (res.scale == 1.0)
        return return_type(std::move(cached));
      double v = res.scale * (*cached)[0];
      if (std::fabs(v) < 1e-14) v = 0.0;
      return return_type(value_type{v});
    }

    // Multiplicity > 1: exact reversal symmetry U6(A,B,ABC,C;AB,BC) <->
    // U6(C,B,ABC,A;BC,AB) holds for ALL m. Pin the larger of (AB, BC) to BC
    // (highest weight) to minimize the solver loop volume and deduplicate.
    const int dAB = u3AB.dim();
    const int dBC = u3BC.dim();
    const std::array<uint32_t, 4> cur_ord = {
        detail::pack_su3(u3A), detail::pack_su3(u3C), detail::pack_su3(u3AB),
        detail::pack_su3(u3BC)};
    const std::array<uint32_t, 4> rev_ord = {
        detail::pack_su3(u3C), detail::pack_su3(u3A), detail::pack_su3(u3BC),
        detail::pack_su3(u3AB)};
    const bool use_rev = (dAB > dBC) || (dAB == dBC && rev_ord < cur_ord);

    if (!use_rev)
    {
#ifdef U3LIB_ENABLE_U3U6_CACHE
      const key_type key = make_key(u3A, u3B, u3ABC, u3C, u3AB, u3BC);
      cached_type ptr;
      auto producer = [&u3A, &u3B, &u3ABC, &u3C, &u3AB, &u3BC, rhoABmax,
                       rhoAB_Cmax, rhoBCmax, rhoA_BCmax](key_type)
      {
        return compute(u3A, u3B, u3ABC, u3C, u3AB, rhoABmax, rhoAB_Cmax, u3BC,
                       rhoBCmax, rhoA_BCmax);
      };
      auto accessor = [&ptr](const auto& element) { ptr = element.second; };
      cache_.visit(key, producer, accessor);
      return return_type(std::move(ptr));
#else
      return return_type(compute(u3A, u3B, u3ABC, u3C, u3AB, rhoABmax,
                                 rhoAB_Cmax, u3BC, rhoBCmax, rhoA_BCmax));
#endif
    }

    // Compute/fetch reversed U6(C, B, ABC, A; BC, AB) on cache miss and
    // transform back via the four interchange matrices Phi, caching the
    // transformed result under key_orig so hot cache hits are O(1) zero-copy.
    auto compute_via_rev = [&]() -> cached_type
    {
      cached_type ur_ptr;
#ifdef U3LIB_ENABLE_U3U6_CACHE
      const key_type key_rev = make_key(u3C, u3B, u3ABC, u3A, u3BC, u3AB);
      auto prod_rev = [&u3A, &u3B, &u3ABC, &u3C, &u3AB, &u3BC, rhoABmax,
                       rhoAB_Cmax, rhoBCmax, rhoA_BCmax](key_type)
      {
        return compute(u3C, u3B, u3ABC, u3A, u3BC, rhoBCmax, rhoA_BCmax, u3AB,
                       rhoABmax, rhoAB_Cmax);
      };
      auto acc_rev = [&ur_ptr](const auto& element)
      { ur_ptr = element.second; };
      cache_.visit(key_rev, prod_rev, acc_rev);
#else
      ur_ptr = compute(u3C, u3B, u3ABC, u3A, u3BC, rhoBCmax, rhoA_BCmax, u3AB,
                       rhoABmax, rhoAB_Cmax);
#endif

      const U3U6<std::span<const double>> ur(
          *ur_ptr, static_cast<size_t>(rhoBCmax),
          static_cast<size_t>(rhoA_BCmax), static_cast<size_t>(rhoABmax),
          static_cast<size_t>(rhoAB_Cmax));
      const u3::irrep z3(0, 0);
      auto get_phi = [&z3](const u3::irrep& X, const u3::irrep& Y,
                           const u3::irrep& Z, int m) -> return_type
      {
        if (m == 1) return return_type(value_type{detail::phi3(X, Y, Z)});
        return u3z6db().get(X, z3, Z, Y, X, 1, m, Y, 1, m);
      };
      const auto pAB = get_phi(u3A, u3B, u3AB, rhoABmax);
      const auto pABC1 = get_phi(u3AB, u3C, u3ABC, rhoAB_Cmax);
      const auto pBC = get_phi(u3B, u3C, u3BC, rhoBCmax);
      const auto pABC2 = get_phi(u3A, u3BC, u3ABC, rhoA_BCmax);

      U3U6<coeffs_t> out(rhoABmax, rhoAB_Cmax, rhoBCmax, rhoA_BCmax);
      for (int a = 0; a < rhoABmax; ++a)
        for (int b = 0; b < rhoAB_Cmax; ++b)
          for (int c = 0; c < rhoBCmax; ++c)
            for (int d = 0; d < rhoA_BCmax; ++d)
            {
              double val = 0.0;
              for (int ap = 0; ap < rhoABmax; ++ap)
              {
                const double fa = pAB[static_cast<size_t>(a) * rhoABmax + ap];
                if (fa == 0.0) continue;
                for (int bp = 0; bp < rhoAB_Cmax; ++bp)
                {
                  const double fab =
                      fa * pABC1[static_cast<size_t>(b) * rhoAB_Cmax + bp];
                  if (fab == 0.0) continue;
                  for (int cp = 0; cp < rhoBCmax; ++cp)
                  {
                    const double fabc =
                        fab * pBC[static_cast<size_t>(c) * rhoBCmax + cp];
                    if (fabc == 0.0) continue;
                    for (int dp = 0; dp < rhoA_BCmax; ++dp)
                      val += fabc * ur(cp, dp, ap, bp) *
                             pABC2[static_cast<size_t>(d) * rhoA_BCmax + dp];
                  }
                }
              }
              out(a, b, c, d) = (std::fabs(val) < 1e-14) ? 0.0 : val;
            }
      return std::make_shared<const value_type>(out.data());
    };

#ifdef U3LIB_ENABLE_U3U6_CACHE
    const key_type key_orig = make_key(u3A, u3B, u3ABC, u3C, u3AB, u3BC);
    cached_type ptr;
    auto prod_orig = [&compute_via_rev](key_type) { return compute_via_rev(); };
    auto acc_orig = [&ptr](const auto& element) { ptr = element.second; };
    cache_.visit(key_orig, prod_orig, acc_orig);
    return return_type(std::move(ptr));
#else
    return return_type(compute_via_rev());
#endif
  }

} // namespace u3
#endif

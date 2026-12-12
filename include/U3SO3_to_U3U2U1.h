#ifndef U3LIB_U3SO3_to_U3U2U1_H
#define U3LIB_U3SO3_to_U3U2U1_H

#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>
#include <utility>
#include <vector>

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include "U3basis.h"

#include <nullspace_solver_qr.h>
#if defined(NULLSPACE_SOLVER_SLEPC)
#include <nullspace_solver_slepc.h>
#elif defined(NULLSPACE_SOLVER_KRANS)
#include <nullspace_solver_krans.h>
#endif

namespace u3
{

  // construction of the canonical basis
  inline std::vector<int> 
  expand_to_gelfand(int M, const std::vector<u3::gelfand>& gArr)
  {
    std::vector<int> indices;

    for (int i = 0; i < gArr.size(); i++)
      if (M == gArr[i].e11() - gArr[i].e22())
        indices.push_back(i);

    return indices;
  }

  // finding the transformation by solving a system of linear equations 
  // resulted from acting L+ = sqrt(2)*(E13 + E32)
  inline auto Lprojection(const std::vector<u3::gelfand>& gArr, 
                          const std::vector<int>& indices)
  {
    // ---- single-pass build (two-pass original kept commented below) ----
    // Evaluate each E13/E23 action once: collect nonzero entries and give each
    // connected target row the next contiguous index lazily.
    const int col_num = indices.size();

    std::vector<Eigen::Triplet<double>> ija;
    int row_num = 0;

    for (int i = 0; i < gArr.size(); i++)
    {
      const auto& g_new = gArr[i];
      bool connected = false;

      for (int j = 0; j < col_num; j++)
      {
        const auto& g = gArr[indices[j]];

        double val = 0.0;
        if      (u3::E13_12(g, g_new)) val = g.e13_12();
        else if (u3::E13_22(g, g_new)) val = g.e13_22();
        else if (u3::E23_12(g_new, g)) val = g.e32_12();
        else if (u3::E23_22(g_new, g)) val = g.e32_22();
        else continue;

        connected = true;
        ija.emplace_back(row_num, j, val);
      }

      if (connected) row_num++;
    }

#ifdef NULLSPACE_SPARSE
    Eigen::SparseMatrix<double> projector(row_num, col_num);
    projector.setFromTriplets(ija.begin(), ija.end());
#else
    Eigen::MatrixXd projector = Eigen::MatrixXd::Zero(row_num, col_num);
    for (const auto& t : ija) projector(t.row(), t.col()) = t.value();
#endif

    return projector;

/* ---- original two-pass version (kept for reference) ----
    std::vector<int> new_indices;

    for (int i = 0; i < gArr.size(); i++)
    {
      const auto& g_new = gArr[i];

      for (int j = 0; j < indices.size(); j++)
      {
        const auto& g = gArr[indices[j]];

        // action of E13
        if (u3::E13_12(g, g_new))
        {
          new_indices.push_back(i);
          break;
        }
        else if (u3::E13_22(g, g_new))
        {
          new_indices.push_back(i);
          break;
        }

        // action of E32
        else if (u3::E23_12(g_new, g))
        {
          new_indices.push_back(i);
          break;
        }
        else if (u3::E23_22(g_new, g))
        {
          new_indices.push_back(i);
          break;
        }
      }
    }

    int row_num = new_indices.size(), col_num = indices.size();

#ifdef NULLSPACE_SPARSE
    std::vector<Eigen::Triplet<double>> ija;
#else
    Eigen::MatrixXd projector(row_num, col_num);
#endif

    for (int i = 0; i < row_num; i++)
    {
      const auto& g_new = gArr[new_indices[i]];

      for (int j = 0; j < col_num; j++)
      {
        const auto& g = gArr[indices[j]];

        // action of E13
        if (u3::E13_12(g, g_new))
#ifdef NULLSPACE_SPARSE
          ija.emplace_back(i, j, g.e13_12());
#else
          projector(i, j) = g.e13_12();
#endif
        else if (u3::E13_22(g, g_new))
#ifdef NULLSPACE_SPARSE
          ija.emplace_back(i, j, g.e13_22());
#else
          projector(i, j) = g.e13_22();
#endif

        // action of E32
        else if (u3::E23_12(g_new, g))

#ifdef NULLSPACE_SPARSE
          ija.emplace_back(i, j, g.e32_12());
#else
          projector(i, j) = g.e32_12();
#endif          
        else if (u3::E23_22(g_new, g))
#ifdef NULLSPACE_SPARSE
          ija.emplace_back(i, j, g.e32_22());
#else
          projector(i, j) = g.e32_22();
#endif 

        else
#ifdef NULLSPACE_SPARSE
          ;
#else
          projector(i, j) = 0.0;
#endif
      }
    }

#ifdef NULLSPACE_SPARSE
    Eigen::SparseMatrix<double> projector(row_num, col_num);
    projector.setFromTriplets(ija.begin(), ija.end());
#endif

    return projector;
*/
  }

  // action of the lowering operator L- = sqrt(2)*(E31 + E23)
  inline auto lowerM(
    const u3::physicalvector& p, const int& M, // M is for the new state
    const std::vector<u3::gelfand>& gArr,
    const std::vector<int>& canoBasis,
    const Eigen::MatrixXd& transformation)
  {
    // normalize coefficient
    double n = std::sqrt(2.0 / ((p.L() - M) * (p.L() + M + 1.0)));

    // store new expansion
    std::vector<int> canoBasis_new = u3::expand_to_gelfand(M, gArr);

    Eigen::MatrixXd transformation_new(canoBasis_new.size(), p.kappa());
    transformation_new.setZero();

    // basis states are obtained by acting with two generators E31 and E23
    for (int i = 0; i < canoBasis_new.size(); i++)
    {
      const auto& g_new = gArr[canoBasis_new[i]];

      for (int j = 0; j < canoBasis.size(); j++)
      {
        const auto& g = gArr[canoBasis[j]];

        if (u3::E13_12(g_new, g))
          transformation_new.row(i) += transformation.row(j) * g.e31_12();
        else if (u3::E13_22(g_new, g))
          transformation_new.row(i) += transformation.row(j) * g.e31_22();
        else if (u3::E23_12(g, g_new))
          transformation_new.row(i) += transformation.row(j) * g.e23_12();
        else if (u3::E23_22(g, g_new))
          transformation_new.row(i) += transformation.row(j) * g.e23_22();
      }

      transformation_new.row(i) *= n;

      double tol = 1e-12;

      for (auto& x : transformation_new.row(i))
        if (std::fabs(x) < tol) x = 0.0;
    }
    return std::make_pair(canoBasis_new, transformation_new);
  }

    // action of the lowering operator L+ = sqrt(2)*(E13 + E32)
  inline auto raiseM(
    const u3::physicalvector& p, const int& M, // M is for the new state
    const std::vector<u3::gelfand>& gArr, 
    const std::vector<int>& canoBasis,
    const Eigen::MatrixXd& transformation)
  {
    // normalize coefficient
    double n = std::sqrt(2.0 / ((p.L() + M) * (p.L() - M + 1.0)));

    // store new expansion
    std::vector<int> canoBasis_new = u3::expand_to_gelfand(M, gArr);

    Eigen::MatrixXd transformation_new(canoBasis_new.size(), p.kappa());
    transformation_new.setZero();

    // basis states are obtained by acting with two generators E31 and E23
    for (int i = 0; i < canoBasis_new.size(); i++)
    {
      const auto& g_new = gArr[canoBasis_new[i]];

      for (int j = 0; j < canoBasis.size(); j++)
      {
        const auto& g = gArr[canoBasis[j]];

        if (u3::E13_12(g, g_new))
          transformation_new.row(i) += transformation.row(j) * g.e13_12();
        else if (u3::E13_22(g, g_new))
          transformation_new.row(i) += transformation.row(j) * g.e13_22();
        else if (u3::E23_12(g_new, g))
          transformation_new.row(i) += transformation.row(j) * g.e32_12();
        else if (u3::E23_22(g_new, g))
          transformation_new.row(i) += transformation.row(j) * g.e32_22();
      }

      transformation_new.row(i) *= n;

      double tol = 1e-12;

      for (auto& x : transformation_new.row(i))
        if (std::fabs(x) < tol) x = 0.0;
    }
    return std::make_pair(canoBasis_new, transformation_new);
  }

  /*
   * Phase conventions for phys_to_cano and phys_to_cano_allM:
   *
   * Once a highest state |(lambda,mu) kappa L L> is chosen, L_- fixes
   * the relative phases of all M states within that same kappa multiplet.
   * The negative-M construction below implements this angular-momentum
   * relation; it must not be confused with full SU(3) irrep conjugation.
   *
   * Define C on Gelfand states by
   *   C|g> = g.conjugate_phase() |g.conjugate()>.
   * With ADD_SU3LIB_PHASE_U3SO3 enabled, distinct conjugate irreps obey
   *   C|(lambda,mu) kappa L M>
   *     = (-1)^(lambda+mu-L+M) |(mu,lambda) kappa L,-M>.
   *
   * For a self-conjugate irrep (n,n), the null-space solver fixes a valid
   * multiplicity basis, but does not require it to diagonalize conjugation:
   *   C|(n,n) kappa L M>
   *     = (-1)^(L-M) sum_kappa' D[kappa',kappa] |(n,n) kappa' L,-M>.
   * In this real basis, D is M-independent, symmetric, and D*D = I.
   * It can mix kappa states (e.g. (4,4), L=2 with the QR solver), so it
   * must not generally be replaced by a scalar phase or the identity.
   * If T_M contains the physical-state columns in the Gelfand basis,
   *   D = (-1)^(L-M) transpose(T_-M) C_GT T_M,
   * where C_GT is the signed Gelfand conjugation map defined above.
   * Diagonalizing D gives a different kappa basis with conjugation signs
   * +/-1; any such basis change must also be applied to coupling coefficients.
   * For an antilinear C, coefficients of superpositions are conjugated too;
   * the formulas above use the real basis coefficients computed here.
   */
  namespace detail
  {
    // Solve the M = L highest-weight physical-to-canonical basis transformation
    // for lam <= mu (or whenever ADD_SU3LIB_PHASE_U3SO3 is disabled).
    // Fast paths bypass Lprojection + nullspace solver:
    //   1. Exact dimension (canoBasis.size() == kappa) -> +I_kappa.
    //   2. Single-row (0, mu) -> O(mu) factorial-free 2-term recurrence
    //      (note (lam, 0) delegates here via conjugation).
    inline Eigen::MatrixXd
    phys_to_cano_hws(const u3::physicalvector& p,
                     const std::vector<u3::gelfand>& gArr,
                     const std::vector<int>& canoBasis)
    {
      if (static_cast<int>(canoBasis.size()) == p.kappa())
        return Eigen::MatrixXd::Identity(p.kappa(), p.kappa());

      if (p.lam() == 0)
      {
        const int mu = p.mu();
        const int L = p.L();
        const int n = (mu - L) / 2 + 1;
        std::vector<double> v(static_cast<std::size_t>(n), 0.0);
        v[0] = 1.0;
        for (int k = 1; k < n; ++k)
        {
          const double num =
              static_cast<double>((mu - L - 2 * k + 2) * (L + k));
          const double den = static_cast<double>((mu - L - 2 * k + 1) * k);
          v[static_cast<std::size_t>(k)] =
              v[static_cast<std::size_t>(k - 1)] * std::sqrt(num / den);
        }
        double norm2 = 0.0;
        for (double x : v) norm2 += x * x;
        const double inv_norm = 1.0 / std::sqrt(norm2);

        Eigen::MatrixXd T(canoBasis.size(), 1);
        for (std::size_t i = 0; i < canoBasis.size(); ++i)
        {
          const int k = p.n13() - gArr[canoBasis[i]].n11();
          T(static_cast<Eigen::Index>(i), 0) =
              v[static_cast<std::size_t>(k)] * inv_norm;
        }
        if (T(0, 0) < 0.0) T = -T;
        return T;
      }

      auto Lproj = u3::Lprojection(gArr, canoBasis);
#if defined(NULLSPACE_SOLVER_KRANS)
      return utils::null_space_krans(Lproj, p.kappa());
#elif defined(NULLSPACE_SOLVER_SLEPC)
      return utils::null_space_slepc(Lproj, p.kappa());
#else
      return utils::null_space(Lproj);
#endif
    }
  } // namespace detail

  // get the transformation for M <= L
#define ADD_SU3LIB_PHASE_U3SO3
  inline std::pair<std::vector<int>, Eigen::MatrixXd> 
    phys_to_cano(const u3::physicalvector& p, int M, 
                 const std::vector<u3::gelfand>& gArr)
  {
    std::vector<int> canoBasis = u3::expand_to_gelfand(p.L(), gArr);
    Eigen::MatrixXd transformation =
        Eigen::MatrixXd::Zero(canoBasis.size(), p.kappa());

    // Step 1: Generate the HWS M = L
#ifdef ADD_SU3LIB_PHASE_U3SO3
    if (p.lam() > p.mu())
    {
      // conjugate irrep
      u3::irrep irr_conj = p.irr().conjugate();
      u3::physicalvector p_conj(irr_conj, p.L());
      std::vector<u3::gelfand> gArr_conj = u3::gelfandBasis(irr_conj);

      // get the transformation
      auto [canoBasis_conj, transformation_conj] =
        u3::phys_to_cano(p_conj, p.L(), gArr_conj);

      const int n33 = p.n33();
      for (size_t i = 0; i < canoBasis_conj.size(); i++)
      {
        const auto& g_conj = gArr_conj[canoBasis_conj[i]];
        double phase = ((g_conj.n22() + g_conj.n11() - p.L()) % 2 == 0) 
                     ? 1.0 : -1.0;
        for (size_t j = 0; j < canoBasis.size(); j++)
        {
          const auto& g = gArr[canoBasis[j]];
          if (g.n12() - n33 == g_conj.n13() - g_conj.n22() &&
              g.n22() - n33 == g_conj.n13() - g_conj.n12() &&
              g.n11() - n33 == g_conj.n13() - g_conj.n12() - g_conj.n22() + g_conj.n11())
          {
            transformation.row(j) = transformation_conj.row(i) * phase;
            break;
          }
        }
      }
    }
    else
    {
      transformation = detail::phys_to_cano_hws(p, gArr, canoBasis);
    }

#else // not defining ADD_SU3LIB_PHASE_U3SO3
    transformation = detail::phys_to_cano_hws(p, gArr, canoBasis);
#endif

    // ensure the nullspace is solved correctly
    assert(p.kappa() == transformation.cols());

    // Step 2: Lowering to abs(M)
    for (int m = p.L() - 1; m >= std::fabs(M); m--)
    {
      auto [canoBasis_new, transformation_new] =
        lowerM(p, m, gArr, canoBasis, transformation);

      transformation = std::move(transformation_new);
      canoBasis = std::move(canoBasis_new);
    }

    // Step 3: if M < 0, generate by conjugation
    if (M < 0)
    {
      std::vector<int> canoBasis_new = u3::expand_to_gelfand(M, gArr);
      Eigen::MatrixXd transformation_new =
          Eigen::MatrixXd::Zero(canoBasis_new.size(), p.kappa());

      for (int j = 0; j < canoBasis_new.size(); j++)
      {
        const auto& g_new = gArr[canoBasis_new[j]];

        for (int k = 0; k < canoBasis.size(); k++)
        {
          const auto& g = gArr[canoBasis[k]];

          if (g.n12() == g_new.n12() && g.n22() == g_new.n22() &&
                g.n12() + g.n22() - g.n11() == g_new.n11())
          {
            double phase = ((p.lam() + p.L() + g.n22() - p.n33()) %
                            2 == 0) ? 1.0 : -1.0;
            transformation_new.row(j) = phase * transformation.row(k);
            break;
          }
        }
      }

      transformation = std::move(transformation_new);
      canoBasis = std::move(canoBasis_new);
    }

    return std::make_pair(canoBasis,transformation);
  }

  inline auto phys_to_cano_allM(const u3::physicalvector& p, 
                                const std::vector<u3::gelfand>& gArr)
  {
    std::vector<std::vector<int>> canoBasis(2 * p.L() + 1);
    std::vector<Eigen::MatrixXd> transformation(2 * p.L() + 1);
    
    // Step 1: Generate the HWS M = L
    canoBasis[0] = u3::expand_to_gelfand(p.L(), gArr);

#ifdef ADD_SU3LIB_PHASE_U3SO3
    if (p.lam() > p.mu())
    {
      transformation[0] = Eigen::MatrixXd::Zero(canoBasis[0].size(), p.kappa());

      // conjugate irrep
      u3::irrep irr_conj = p.irr().conjugate();
      u3::physicalvector p_conj(irr_conj, p.L());
      std::vector<u3::gelfand> gArr_conj = u3::gelfandBasis(irr_conj);

      // get the transformation
      auto [canoBasis_conj, transformation_conj] =
        u3::phys_to_cano(p_conj, p.L(), gArr_conj);

      const int n33 = p.n33();
      for (size_t i = 0; i < canoBasis_conj.size(); i++)
      {
        const auto& g_conj = gArr_conj[canoBasis_conj[i]];

        double phase = ((g_conj.n22() + g_conj.n11() - p.L()) % 2 == 0) 
                     ? 1.0 : -1.0;
        for (size_t j = 0; j < canoBasis[0].size(); j++)
        {
          const auto& g = gArr[canoBasis[0][j]];
          if (g.n12() - n33 == g_conj.n13() - g_conj.n22() &&
              g.n22() - n33 == g_conj.n13() - g_conj.n12() &&
              g.n11() - n33 == g_conj.n13() - g_conj.n12() - g_conj.n22() + g_conj.n11())
          {
            transformation[0].row(j) = transformation_conj.row(i) * phase;
            break;
          }
        }
      }
    }
    else
    {
      transformation[0] = detail::phys_to_cano_hws(p, gArr, canoBasis[0]);
    }

#else // not defining ADD_SU3LIB_PHASE_U3SO3
    transformation[0] = detail::phys_to_cano_hws(p, gArr, canoBasis[0]);
#endif

    // ensure the nullspace is solved correctly
    assert(p.kappa() == transformation[0].cols());

    // Step 2: Lowering to M = 0 (lowerM computes the new expansion itself)
    for (int m = p.L() - 1; m >= 0; m--)
    {
      auto x = p.L() - m;
      std::tie(canoBasis[x], transformation[x]) = lowerM(
        p, m, gArr, canoBasis[x - 1], transformation[x - 1]);
    }

    // Step 3: generate M < 0 by conjugation
    for (int m = -1; m >= -p.L(); m--)
    {
      auto x_m = p.L() - m, x_p = p.L() + m;
      canoBasis[x_m] = u3::expand_to_gelfand(m, gArr);
      transformation[x_m] = 
          Eigen::MatrixXd::Zero(canoBasis[x_m].size(), p.kappa());

      for (int j = 0; j < canoBasis[x_m].size(); j++)
      {
        const auto& g_new = gArr[canoBasis[x_m][j]];

        for (int k = 0; k < canoBasis[x_p].size(); k++)
        {
          const auto& g = gArr[canoBasis[x_p][k]];

          if (g.n12() == g_new.n12() && g.n22() == g_new.n22() &&
              g.n12() + g.n22() - g.n11() == g_new.n11())
          {
            double phase = ((p.lam() + p.L() + g.n22() - p.n33()) %
                              2 == 0) ? 1.0 : -1.0;
            transformation[x_m].row(j) = phase 
                * transformation[x_p].row(k);
            break;
          }
        }
      }
    }

    return std::make_pair(canoBasis,transformation);
  }

} // namespace u3

#endif

/*
  // finding the transformation by solving a system of linear equations 
  // resulted from acting L+ = sqrt(2)*(E13+E32)
  inline auto Lprojection(u3::physicalvector& physvec, 
    const std::vector<u3::gelfand>& gArr, std::vector<int>& indices)
  {

    std::vector<int> new_indices;

    for (int i = 0; i < gArr.size(); i++)
    {
      for (int j = 0; j < indices.size(); j++)
      {
        // action of E13
        if (u3::E13_12(gArr[indices[j]], gArr[i]))
        {
          new_indices.push_back(i);
          break;
        }
        else if (u3::E13_22(gArr[indices[j]], gArr[i]))
        {
          new_indices.push_back(i);
          break;
        }

        // action of E32
        else if (u3::E23_12(gArr[i], gArr[indices[j]]))
        {
          new_indices.push_back(i);
          break;
        }
        else if (u3::E23_22(gArr[i], gArr[indices[j]]))
        {
          new_indices.push_back(i);
          break;
        }
      }
    }

    int row_num = new_indices.size(), col_num = indices.size();

#ifdef NULLSPACE_SPARSE
    std::vector<Eigen::Triplet<double>> ija;
#else
    Eigen::MatrixXd projector(row_num, col_num);
#endif

    for (int i = 0; i < row_num; i++)
    {
      for (int j = 0; j < col_num; j++)
      {
        // action of E13
        if (u3::E13_12(gArr[indices[j]], gArr[new_indices[i]]))
#ifdef NULLSPACE_SPARSE
          ija.emplace_back(i, j, gArr[indices[j]].e13_12());
#else
          projector(i, j) = gArr[indices[j]].e13_12();
#endif
        else if (u3::E13_22(gArr[indices[j]], gArr[new_indices[i]]))
#ifdef NULLSPACE_SPARSE
          ija.emplace_back(i, j, gArr[indices[j]].e13_22());
#else
          projector(i, j) = gArr[indices[j]].e13_22();
#endif

        // action of E32
        else if (u3::E23_12(gArr[new_indices[i]], gArr[indices[j]]))

#ifdef NULLSPACE_SPARSE
          ija.emplace_back(i, j, gArr[indices[j]].e32_12());
#else
          projector(i, j) = gArr[indices[j]].e32_12();
#endif          
        else if (u3::E23_22(gArr[new_indices[i]], gArr[indices[j]]))
#ifdef NULLSPACE_SPARSE
          ija.emplace_back(i, j, gArr[indices[j]].e32_22());
#else
          projector(i, j) = gArr[indices[j]].e32_22();
#endif

        else
#ifdef NULLSPACE_SPARSE
          ;
#else
          projector(i, j) = 0.0;
#endif
      }
    }

#ifdef NULLSPACE_SPARSE
    Eigen::SparseMatrix<double> projector(row_num, col_num);
    projector.setFromTriplets(ija.begin(), ija.end());
#endif

    return projector;
  }

  // action of the lowering operator L- = sqrt(2)*(E31 + E23)
  inline auto lowerM(
    const u3::physicalvector& p, const int& M, // M is for the new state
    const std::vector<u3::gelfand>& gArr, 
    const std::vector<int>& canoBasis,
    const Eigen::MatrixXd& transformation)
  {
    // normalize coefficient
    double n = std::sqrt(2.0 / ((p.L - M) * (p.L + M + 1.0)));

    // store new expansion
    std::vector<int> canoBasis_new = u3::expand_to_gelfand(M, gArr);

    Eigen::MatrixXd transformation_new(canoBasis_new.size(), p.kappa);
    transformation_new.setZero();

    // basis states are obtained by acting with two generators E31 and E23
    for (int i = 0; i < canoBasis_new.size(); i++)
    {
      const auto& g_new = gArr[canoBasis_new[i]];

      for (int j = 0; j < canoBasis.size(); j++)
      {
        const auto& g = gArr[canoBasis[j]];

        if (u3::E13_12(gArr[canoBasis_new[i]], gArr[canoBasis[j]]))
          transformation_new.row(i) +=
                transformation.row(j) * gArr[canoBasis[j]].e31_12();
        else if (u3::E13_22(gArr[canoBasis_new[i]], gArr[canoBasis[j]]))
          transformation_new.row(i) +=
                transformation.row(j) * gArr[canoBasis[j]].e31_22();
        else if (u3::E23_12(gArr[canoBasis[j]], gArr[canoBasis_new[i]]))
          transformation_new.row(i) +=
                transformation.row(j) * gArr[canoBasis[j]].e23_12();
        else if (u3::E23_22(gArr[canoBasis[j]], gArr[canoBasis_new[i]]))
          transformation_new.row(i) +=
                transformation.row(j) * gArr[canoBasis[j]].e23_22();

      transformation_new.row(i) *= n;

#ifdef NULLSPACE_SPARSE
        double tol = 1e-12;
#else
        double tol = 1e-12;
#endif

      for (auto& x : transformation_new.row(i))
        if (std::fabs(x) < tol) x = 0.0;
    }
    return std::make_pair(canoBasis_new, transformation_new);
  }
*/

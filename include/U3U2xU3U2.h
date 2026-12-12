#ifndef U3LIB_U3U2XU3U2_H
#define U3LIB_U3U2XU3U2_H

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <memory>
#include <tuple>
#include <utility>
#include <vector>

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include "Definitions.h"
#ifdef TIME_WIGU3U2
#include <chrono>
#endif

#include "U3basis.h"
#include "U3decomposition.h"
#include "internal/U3analytical.h"

#include <Cache.h>
#include <Int.h>
#include <so3Coeffs/SO3_CGC.h>

#include <nullspace_solver_qr.h>
#if defined(NULLSPACE_SOLVER_SLEPC)
#include <nullspace_solver_slepc.h>
#elif defined(NULLSPACE_SOLVER_KRANS)
#include <nullspace_solver_krans.h>
#endif

#include <omp.h>

namespace u3
{
  class WigU3U2_coeffs
  {
    u3::irrep u3a_, u3b_, u3c_;

    std::size_t rhomax_;

    std::size_t D1_, D2_, D3_, D4_;

    struct Record
    {
      int p1, q1;
      int kmin, kmax;
      std::size_t first_row;
    };

    std::vector<Record> records_;

    std::vector<int> computed_;

    Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>
        coeffs_;

    std::size_t record_index(int pa, int qa, int pb, int qb) const
    {
      assert(pa >= 0);
      assert(pa <= u3a_.lam());

      assert(qa >= 0);
      assert(qa <= u3a_.mu());

      assert(pb >= 0);
      assert(pb <= u3b_.lam());

      assert(qb >= 0);
      assert(qb <= u3b_.mu());

      std::size_t index = ((pa * D2_ + qa) * D3_ + pb) * D4_ + qb;

      assert(index < records_.size());

      return index;
    }

    const auto& record(int pa, int qa, int pb, int qb) const
    {
      return records_[record_index(pa, qa, pb, qb)];
    }

    auto& record(int pa, int qa, int pb, int qb)
    {
      return records_[record_index(pa, qa, pb, qb)];
    }

  public:
    struct Accessor
    {
      bool allowed;
      bool computed;
      std::size_t row;
    };

    WigU3U2_coeffs(const u3::irrep& u3a, const u3::irrep& u3b,
                   const u3::irrep& u3c, int rhomax)
        : u3a_(u3a), u3b_(u3b), u3c_(u3c), rhomax_(rhomax)
    {
      assert(rhomax > 0);

      assert(u3a.n33() == 0);
      assert(u3b.n33() == 0);
      assert(u3c.n33() == 0);

      D1_ = u3a.lam() + 1;
      D2_ = u3a.mu() + 1;
      D3_ = u3b.lam() + 1;
      D4_ = u3b.mu() + 1;

      records_.resize(D1_ * D2_ * D3_ * D4_);

      int temp = 2 * (u3c.n13() - 2 * u3c.n23() + u3c.n33());

      std::size_t row = 0;

      for (int pa = 0; pa <= u3a.lam(); pa++)
        for (int qa = 0; qa <= u3a.mu(); qa++)
        {
          u3::gelfand gA(u3a.n13(), u3a.n23(), u3a.n33(), u3a.n23() + pa,
                         u3a.n23() - qa, u3a.n23() - qa);

          for (int pb = 0; pb <= u3b.lam(); pb++)
            for (int qb = 0; qb <= u3b.mu(); qb++)
            {
              u3::gelfand gB(u3b.n13(), u3b.n23(), u3b.n33(), u3b.n23() + pb,
                             u3b.n23() - qb, u3b.n23() - qb);

              int Q = temp - gA.epsilon() - gB.epsilon();
              assert(Q % 3 == 0);
              int R = Q / 3;

              int p1 = (R >= 0) ? R : 0;
              int q1 = (R >= 0) ? 0 : -R;

              // epsilon-selection rule:
              int ub1 = std::min(u3c.lam() - p1, u3c.mu() - q1);

              // Lambda-selection rule:
              int absR = std::abs(R);
              int lb2 = std::abs(gA.Lambdax2() - gB.Lambdax2()) - absR;
              int ub2 = gA.Lambdax2() + gB.Lambdax2() - absR;

              // combine selection rules:
              int kmin = (std::max(0, lb2) + 1) / 2;
              int kmax = std::min(2 * ub1, ub2) / 2;

              record(pa, qa, pb, qb) = {p1, q1, kmin, kmax, row};

              if (kmax >= kmin)
                row += kmax - kmin + 1;
            }
        }
      
      coeffs_.resize(row, rhomax);
      coeffs_.setZero();

      computed_.resize(row, 0);
    }

    /*
    void normalize()
    {
      u3a_.normalize();
      u3b_.normalize();
      u3c_.normalize();
    }
    */

    Accessor access(int n12a, int n22a, int n12b, int n22b, int n12c,
                    int n22c) const
    {
      int pa = n12a - u3a_.n23();
      int qa = u3a_.n23() - n22a;
      int pb = n12b - u3b_.n23();
      int qb = u3b_.n23() - n22b;

      const auto& rec = record(pa, qa, pb, qb);

      if (rec.kmax < rec.kmin)
        return {false, false, 0};

      int k1 = n12c - u3c_.n23() - rec.p1;
      int k2 = u3c_.n23() - n22c - rec.q1;

      if (k1 != k2)
        return {false, false, 0};

      if ((k1 < rec.kmin) || (k1 > rec.kmax))
        return {false, false, 0};

      std::size_t row = rec.first_row + k1 - rec.kmin;

      assert(row < coeffs_.rows());

      return {true, computed_[row] == rhomax_, row};
    }

    double get(const Accessor& acc, int rho) const
    {
      assert(acc.allowed == true);
      assert(acc.computed == true);

      return coeffs_(acc.row, rho);
    }

    void set(const Accessor& acc, int rho, double value)
    {
      assert(acc.allowed == true);

      coeffs_(acc.row, rho) = value;

      computed_[acc.row]++;
    }

    auto get_row(const Accessor& acc) const
    {
      assert(acc.allowed == true);
      assert(acc.computed == true);

      return coeffs_.row(acc.row);
    }

    // Row lookup with the same filters as WigU3U2_db::get: not-allowed when
    // the U(2) triangle rule fails for the U(2) labels or the row is outside
    // the selection rules. Lets consumers holding the coeffs object (via
    // WigU3U2_db::get_coeffs) resolve rows locally, without going back to the
    // shared cache. Labels must be normalized (n33 subtracted), as in the
    // stored irreps.
    Accessor find_row(int n12a, int n22a, int n12b, int n22b, int n12c,
                      int n22c) const
    {
      if (u2::mult(n12a - n22a, n12b - n22b, n12c - n22c) == 0)
        return {false, false, 0};

      auto acc = access(n12a, n22a, n12b, n22b, n12c, n22c);
      assert(!acc.allowed || acc.computed);

      return acc;
    }

    template <typename T>
    void set_row(const Accessor& acc, T&& values)
    {
      assert(acc.allowed == true);

      coeffs_.row(acc.row) = std::forward<T>(values);

      computed_[acc.row] = rhomax_;
    }

    std::size_t size() const { return coeffs_.rows(); }

    int rhomax() const { return rhomax_; }

    const auto& matrix() const { return coeffs_; }

    // Direct row-index accessors and iteration for analytical / symmetry builders.
    void fill_all(double value)
    {
      coeffs_.setConstant(value);
      std::fill(computed_.begin(), computed_.end(), static_cast<int>(rhomax_));
    }

    void set_scalar(std::size_t row, double value)
    {
      assert(rhomax_ == 1);
      assert(row < static_cast<std::size_t>(coeffs_.rows()));
      coeffs_(row, 0) = value;
      computed_[row] = 1;
    }

    double get_scalar(std::size_t row) const
    {
      assert(rhomax_ == 1);
      assert(row < static_cast<std::size_t>(coeffs_.rows()));
      assert(computed_[row] == 1);
      return coeffs_(row, 0);
    }

    template <typename Fn>
    void for_each_row(Fn&& fn) const
    {
      for (int pa = 0; pa <= u3a_.lam(); ++pa)
      {
        const int n12a = u3a_.n23() + pa;
        for (int qa = 0; qa <= u3a_.mu(); ++qa)
        {
          const int n22a = u3a_.n23() - qa;
          for (int pb = 0; pb <= u3b_.lam(); ++pb)
          {
            const int n12b = u3b_.n23() + pb;
            for (int qb = 0; qb <= u3b_.mu(); ++qb)
            {
              const int n22b = u3b_.n23() - qb;
              const auto& rec = record(pa, qa, pb, qb);
              for (int k = rec.kmin; k <= rec.kmax; ++k)
              {
                const int n12c = u3c_.n23() + rec.p1 + k;
                const int n22c = u3c_.n23() - rec.q1 - k;
                const std::size_t row =
                    rec.first_row + static_cast<std::size_t>(k - rec.kmin);
                fn(n12a, n22a, n12b, n22b, n12c, n22c, row);
              }
            }
          }
        }
      }
    }
  };

  // expansion of a coupled gelfand basis state (u3c) in terms of those
  // uncoupled ones based on the weight selection rule; hence, this expansion is
  // the same for those other coupled states that have the same weight with the
  // state being expanded. Here indices of the uncoupled states are stored.
  inline std::vector<std::pair<int, int>>
  expand_to_uncoupled(const u3::gelfand& g3,
                      const std::vector<u3::gelfand>& gArr1,
                      const std::vector<u3::gelfand>& gArr2)
  {
    int x = (gArr1[0].n13() + gArr1[0].n23() + gArr2[0].n13() + gArr2[0].n23() -
             g3.n13() - g3.n23());

    assert(x % 3 == 0);

    x /= 3;
    //std::cout << x << std::endl;

    std::vector<std::pair<int, int>> indices;
    for (int i = 0; i < gArr1.size(); i++)
    {
      for (int j = 0; j < gArr2.size(); j++)
      {
        if ((gArr1[i].e22() + gArr2[j].e22()) == (g3.e22() + x) &&
            (gArr1[i].e11() + gArr2[j].e11()) == (g3.e11() + x))
        {
          indices.emplace_back(i, j);
        }
      }
    }
    return indices;
  }

  // build the matrix representating a system of linear equations resulting from
  // the action two generators E23 and E12 that annihiliate the highest weight
  // state
  inline auto E23E12(const std::vector<u3::gelfand>& gArr1,
              const std::vector<u3::gelfand>& gArr2,
              std::vector<std::pair<int, int>>& indices)
  {
    // ---- single-pass build (two-pass original kept commented below) ----
    // Each valid raise of a child state gives its parent (the matrix row) AND
    // the value directly: E12/E23_12/E23_22 ARE exactly the n11/n12/n22 raises
    // (see U3basis.h), so the old pass 2 only re-derived what pass 1 found.
    const int col_num = indices.size();

    std::map<std::pair<int, int>, int> parent_row; // parent (g1,g2) -> row
    std::vector<Eigen::Triplet<double>> ija;
    int row_num = 0;

    auto add = [&](int pi, int pj, int col, double val)
    {
      auto [it, inserted] = parent_row.try_emplace({pi, pj}, row_num);
      if (inserted) row_num++;
      ija.emplace_back(it->second, col, val);
    };

    for (int k = 0; k < col_num; k++)
    {
      const int g1 = indices[k].first, g2 = indices[k].second;
      const u3::gelfand& G1 = gArr1[g1];
      const u3::gelfand& G2 = gArr2[g2];

      // parents of the first state (operator acts on g1, g2 unchanged)
      u3::gelfand t = G1; t.n11(t.n11() + 1);
      if (t.check()) add(u3::findGelfand(t, gArr1), g2, k, G1.e12());
      t = G1; t.n12(t.n12() + 1);
      if (t.check()) add(u3::findGelfand(t, gArr1), g2, k, G1.e23_12());
      t = G1; t.n22(t.n22() + 1);
      if (t.check()) add(u3::findGelfand(t, gArr1), g2, k, G1.e23_22());

      // parents of the second state (operator acts on g2, g1 unchanged)
      t = G2; t.n11(t.n11() + 1);
      if (t.check()) add(g1, u3::findGelfand(t, gArr2), k, G2.e12());
      t = G2; t.n12(t.n12() + 1);
      if (t.check()) add(g1, u3::findGelfand(t, gArr2), k, G2.e23_12());
      t = G2; t.n22(t.n22() + 1);
      if (t.check()) add(g1, u3::findGelfand(t, gArr2), k, G2.e23_22());
    }

#ifdef NULLSPACE_SPARSE
    Eigen::SparseMatrix<double> mat(row_num, col_num);
    mat.setFromTriplets(ija.begin(), ija.end());
#else
    Eigen::MatrixXd mat = Eigen::MatrixXd::Zero(row_num, col_num);
    for (const auto& t : ija) mat(t.row(), t.col()) = t.value();
#endif

    return mat;

/* ---- original two-pass version (kept for reference) ----
    int col_num = indices.size();

    std::vector<std::pair<int, int>> new_indices; // store the parent states

    for (int k = 0; k < indices.size(); k++)
    {
      int g1 = indices[k].first, g2 = indices[k].second;

      // parent of the first state
      u3::gelfand g1_n11p1 = gArr1[g1];
      g1_n11p1.n11(g1_n11p1.n11() + 1);
      if (g1_n11p1.check())
      {
        auto i = u3::findGelfand(g1_n11p1, gArr1);
        std::pair<int, int> p(i, g2);
        auto it = std::find(new_indices.begin(), new_indices.end(), p);
        if (it == new_indices.end())
          new_indices.push_back(p);
      }

      u3::gelfand g1_n12p1 = gArr1[g1];
      g1_n12p1.n12(g1_n12p1.n12() + 1);
      if (g1_n12p1.check())
      {
        auto i = u3::findGelfand(g1_n12p1, gArr1);
        std::pair<int, int> p(i, g2);
        auto it = std::find(new_indices.begin(), new_indices.end(), p);
        if (it == new_indices.end())
          new_indices.push_back(p);
      }

      u3::gelfand g1_n22p1 = gArr1[g1];
      g1_n22p1.n22(g1_n22p1.n22() + 1);
      if (g1_n22p1.check())
      {
        auto i = u3::findGelfand(g1_n22p1, gArr1);
        std::pair<int, int> p(i, g2);
        auto it = std::find(new_indices.begin(), new_indices.end(), p);
        if (it == new_indices.end())
          new_indices.push_back(p);
      }

      // parent of the second state
      u3::gelfand g2_n11p1 = gArr2[g2];
      g2_n11p1.n11(g2_n11p1.n11() + 1);
      if (g2_n11p1.check())
      {
        auto i = u3::findGelfand(g2_n11p1, gArr2);
        std::pair<int, int> p(g1, i);
        auto it = std::find(new_indices.begin(), new_indices.end(), p);
        if (it == new_indices.end())
          new_indices.push_back(p);
      }

      u3::gelfand g2_n12p1 = gArr2[g2];
      g2_n12p1.n12(g2_n12p1.n12() + 1);
      if (g2_n12p1.check())
      {
        auto i = u3::findGelfand(g2_n12p1, gArr2);
        std::pair<int, int> p(g1, i);
        auto it = std::find(new_indices.begin(), new_indices.end(), p);
        if (it == new_indices.end())
          new_indices.push_back(p);
      }

      u3::gelfand g2_n22p1 = gArr2[g2];
      g2_n22p1.n22(g2_n22p1.n22() + 1);
      if (g2_n22p1.check())
      {
        auto i = u3::findGelfand(g2_n22p1, gArr2);
        std::pair<int, int> p(g1, i);
        auto it = std::find(new_indices.begin(), new_indices.end(), p);
        if (it == new_indices.end())
          new_indices.push_back(p);
      }
    }

    // for (const auto& p : new_indices) {
    // std::cout << "(" << p.first << ", " << p.second << ")\n";
    //}

    int row_num = new_indices.size();

#ifdef NULLSPACE_SPARSE
    std::vector<Eigen::Triplet<double>> ija;
#else
    Eigen::MatrixXd mat(row_num, col_num);
#endif

    for (int i = 0; i < row_num; i++)
    {
      int new_g1 = new_indices[i].first, new_g2 = new_indices[i].second;
      for (int j = 0; j < col_num; j++)
      {
        int g1 = indices[j].first, g2 = indices[j].second;
        // action of E23
        if (u3::E23_12(gArr1[g1], gArr1[new_g1]) && new_g2 == g2)
#ifdef NULLSPACE_SPARSE
          ija.emplace_back(i, j, gArr1[g1].e23_12());
#else
          mat(i, j) = gArr1[g1].e23_12();
#endif
        else if (u3::E23_22(gArr1[g1], gArr1[new_g1]) && new_g2 == g2)
#ifdef NULLSPACE_SPARSE
          ija.emplace_back(i, j, gArr1[g1].e23_22());
#else
          mat(i, j) = gArr1[g1].e23_22();
#endif
        else if (new_g1 == g1 && u3::E23_12(gArr2[g2], gArr2[new_g2]))
#ifdef NULLSPACE_SPARSE
          ija.emplace_back(i, j, gArr2[g2].e23_12());
#else
          mat(i, j) = gArr2[g2].e23_12();
#endif
        else if (new_g1 == g1 && u3::E23_22(gArr2[g2], gArr2[new_g2]))
#ifdef NULLSPACE_SPARSE
          ija.emplace_back(i, j, gArr2[g2].e23_22());
#else
          mat(i, j) = gArr2[g2].e23_22();
#endif

        // action of E12
        else if (u3::E12(gArr1[g1], gArr1[new_g1]) && new_g2 == g2)
#ifdef NULLSPACE_SPARSE
          ija.emplace_back(i, j, gArr1[g1].e12());
#else
          mat(i, j) = gArr1[g1].e12();
#endif
        else if (new_g1 == g1 && u3::E12(gArr2[g2], gArr2[new_g2]))
#ifdef NULLSPACE_SPARSE
          ija.emplace_back(i, j, gArr2[g2].e12());
#else
          mat(i, j) = gArr2[g2].e12();
#endif

        else
#ifdef NULLSPACE_SPARSE
          ;
#else
          mat(i, j) = 0.0;
#endif
      }
    }

#ifdef NULLSPACE_SPARSE
    Eigen::SparseMatrix<double> mat(row_num, col_num);
    mat.setFromTriplets(ija.begin(), ija.end());
#endif

    return mat;
*/
  }

  // we only want to store reduced U(3)->U(2) coupling coefficients,
  // so the label n11 does not matter

  // highest-weight reduced coefficients
  // / n13a n23a n33a ; n13b n23b n33b || n13c n23c n33c \
  // \   n12a  n22a       n12b  n22b   ||   n13c n23c    /_rho

  inline void HighestWeightReducedCoeffs(const std::vector<u3::gelfand>& gArr1,
                                         const std::vector<u3::gelfand>& gArr2,
                                         const std::vector<u3::gelfand>& gArr3,
                                         WigU3U2_coeffs& coeffs)
  {
    auto& cgcs = utils::cgcs();

    std::vector<std::pair<int, int>> indices =
        expand_to_uncoupled(gArr3[0], gArr1, gArr2);

    Eigen::MatrixXd nullspace;
    if (static_cast<int>(indices.size()) == coeffs.rhomax())
    {
      // Stretched highest weight: the weight space dimension equals the outer
      // multiplicity, so the raising equations vanish identically.
      nullspace = Eigen::MatrixXd::Identity(coeffs.rhomax(), coeffs.rhomax());
    }
    else
    {
      auto mat = E23E12(gArr1, gArr2, indices);

#if defined(NULLSPACE_SOLVER_KRANS)
      nullspace = utils::null_space_krans(mat, coeffs.rhomax());
#elif defined(NULLSPACE_SOLVER_SLEPC)
      nullspace = utils::null_space_slepc(mat, coeffs.rhomax());
#else
      nullspace = utils::null_space(mat);
#endif
    }

    //std::cout << nullspace << std::endl;

    for (int i = 0; i < indices.size(); i++)
    {
      int i1 = indices[i].first, i2 = indices[i].second;

      auto acc = coeffs.access(gArr1[i1].n12(), gArr1[i1].n22(), 
                               gArr2[i2].n12(), gArr2[i2].n22(), 
                               gArr3[0].n12(), gArr3[0].n22());

      if (acc.computed == false)
      {
        int jj1 = gArr1[i1].Lambdax2(), mm1 = gArr1[i1].MLambdax2(),
            jj2 = gArr2[i2].Lambdax2(), mm2 = gArr2[i2].MLambdax2(),
            jj3 = gArr3[0].Lambdax2(), mm3 = gArr3[0].MLambdax2();

        double cgc = cgcs.get({jj1, jj2, jj3, mm1, mm2, mm3});

        if (std::fabs(cgc) != 0.0)
          coeffs.set_row(acc, nullspace.row(i) / cgc);
/*
        if ((mm1 + mm2) == mm3 && std::fabs(jj1 - jj2) <= jj3 &&
            (jj1 + jj2) >= jj3)
          coeffs.set_row(acc, nullspace.row(i) / cgc);
*/
      }
    }

    return;
  }

  // lower-weight reduced coefficients
  // / n13a n23a n33a ; n13b n23b n33b || n13c n23c n33c \
  // \   n12a  n22a       n12b  n22b   ||   n12c n22c    /_rho

  // build with E32
  inline void E32(int parent_g3, int& row, int rhomax,
                  std::vector<int>& same_weight_gArr3,
                  std::vector<std::pair<int, int>>& uncoupled_same_weight_gArr3,
                  const std::vector<u3::gelfand>& gArr1,
                  const std::vector<u3::gelfand>& gArr2,
                  const std::vector<u3::gelfand>& gArr3, Eigen::MatrixXd& b,
                  std::vector<Eigen::MatrixXd>& E32E31, WigU3U2_coeffs& coeffs)
  {
    auto& cgcs = utils::cgcs();

    int jj3 = gArr3[parent_g3].Lambdax2(), mm3 = gArr3[parent_g3].MLambdax2();

    // loop over daughter states
    for (int j = 0; j < same_weight_gArr3.size(); j++)
      if (u3::E23_12(gArr3[same_weight_gArr3[j]], gArr3[parent_g3]))
        b(row, j) = gArr3[parent_g3].e32_12();
      else if (u3::E23_22(gArr3[same_weight_gArr3[j]], gArr3[parent_g3]))
        b(row, j) = gArr3[parent_g3].e32_22();
      else
        b(row, j) = 0.0;

    for (int j = 0; j < uncoupled_same_weight_gArr3.size(); j++)
    {
      int g1 = uncoupled_same_weight_gArr3[j].first,
          g2 = uncoupled_same_weight_gArr3[j].second;

      // act on the first state
      u3::gelfand g1_n12p1 = gArr1[g1];
      g1_n12p1.n12(g1_n12p1.n12() + 1);
      if (g1_n12p1.check())
      {
        int jj1 = g1_n12p1.Lambdax2(), mm1 = g1_n12p1.MLambdax2(),
            jj2 = gArr2[g2].Lambdax2(), mm2 = gArr2[g2].MLambdax2();

        if ((mm1 + mm2) == mm3 && std::fabs(jj1 - jj2) <= jj3 &&
            (jj1 + jj2) >= jj3)
        {
          double factor = g1_n12p1.e32_12();

          double cgc = cgcs.get({jj1, jj2, jj3, mm1, mm2, mm3});
          
          auto acc = coeffs.access(g1_n12p1.n12(), g1_n12p1.n22(), 
                                   gArr2[g2].n12(), gArr2[g2].n22(), 
                                   gArr3[parent_g3].n12(), gArr3[parent_g3].n22());

          for (int r = 0; r < rhomax; r++)
            E32E31[r](row, j) += coeffs.get(acc, r) * cgc * factor;
        }
      }

      u3::gelfand g1_n22p1 = gArr1[g1];
      g1_n22p1.n22(g1_n22p1.n22() + 1);
      if (g1_n22p1.check())
      {
        int jj1 = g1_n22p1.Lambdax2(), mm1 = g1_n22p1.MLambdax2(),
            jj2 = gArr2[g2].Lambdax2(), mm2 = gArr2[g2].MLambdax2();

        if ((mm1 + mm2) == mm3 && std::fabs(jj1 - jj2) <= jj3 &&
            (jj1 + jj2) >= jj3)
        {
          double factor = g1_n22p1.e32_22();

          double cgc = cgcs.get({jj1, jj2, jj3, mm1, mm2, mm3});

          auto acc = coeffs.access(g1_n22p1.n12(), g1_n22p1.n22(), 
                                   gArr2[g2].n12(), gArr2[g2].n22(), 
                                   gArr3[parent_g3].n12(), gArr3[parent_g3].n22());

          for (int r = 0; r < rhomax; r++)
            E32E31[r](row, j) += coeffs.get(acc, r) * cgc * factor;
        }
      }

      // act on the second state
      u3::gelfand g2_n12p1 = gArr2[g2];
      g2_n12p1.n12(g2_n12p1.n12() + 1);
      if (g2_n12p1.check())
      {
        int jj2 = g2_n12p1.Lambdax2(), mm2 = g2_n12p1.MLambdax2(),
            jj1 = gArr1[g1].Lambdax2(), mm1 = gArr1[g1].MLambdax2();

        if ((mm1 + mm2) == mm3 && std::fabs(jj1 - jj2) <= jj3 &&
            (jj1 + jj2) >= jj3)
        {
          double factor = g2_n12p1.e32_12();

          double cgc = cgcs.get({jj1, jj2, jj3, mm1, mm2, mm3});

          auto acc = coeffs.access(gArr1[g1].n12(), gArr1[g1].n22(), 
                                   g2_n12p1.n12(), g2_n12p1.n22(), 
                                   gArr3[parent_g3].n12(), gArr3[parent_g3].n22());

          for (int r = 0; r < rhomax; r++)
            E32E31[r](row, j) += coeffs.get(acc, r) * cgc * factor;
        }
      }

      u3::gelfand g2_n22p1 = gArr2[g2];
      g2_n22p1.n22(g2_n22p1.n22() + 1);
      if (g2_n22p1.check())
      {
        int jj2 = g2_n22p1.Lambdax2(), mm2 = g2_n22p1.MLambdax2(),
            jj1 = gArr1[g1].Lambdax2(), mm1 = gArr1[g1].MLambdax2();

        if ((mm1 + mm2) == mm3 && std::fabs(jj1 - jj2) <= jj3 &&
            (jj1 + jj2) >= jj3)
        {
          double factor = g2_n22p1.e32_22();

          double cgc = cgcs.get({jj1, jj2, jj3, mm1, mm2, mm3});

          auto acc = coeffs.access(gArr1[g1].n12(), gArr1[g1].n22(), 
                                   g2_n22p1.n12(), g2_n22p1.n22(), 
                                   gArr3[parent_g3].n12(), gArr3[parent_g3].n22());

          for (int r = 0; r < rhomax; r++)
            E32E31[r](row, j) += coeffs.get(acc, r) * cgc * factor;
        }
      }
    }
    row++;
    return;
  }

  // build with E31
  inline void E31(int parent_g3, int& row, int rhomax,
                  std::vector<int>& same_weight_gArr3,
                  std::vector<std::pair<int, int>>& uncoupled_same_weight_gArr3,
                  const std::vector<u3::gelfand>& gArr1,
                  const std::vector<u3::gelfand>& gArr2,
                  const std::vector<u3::gelfand>& gArr3, Eigen::MatrixXd& b,
                  std::vector<Eigen::MatrixXd>& E32E31, WigU3U2_coeffs& coeffs)
  {
    auto& cgcs = utils::cgcs();

    int jj3 = gArr3[parent_g3].Lambdax2(), mm3 = gArr3[parent_g3].MLambdax2();

    // loop over daughter states
    for (int j = 0; j < same_weight_gArr3.size(); j++)
      if (u3::E13_12(gArr3[same_weight_gArr3[j]], gArr3[parent_g3]))
        b(row, j) = gArr3[parent_g3].e31_12();
      else if (u3::E13_22(gArr3[same_weight_gArr3[j]], gArr3[parent_g3]))
        b(row, j) = gArr3[parent_g3].e31_22();
      else
        b(row, j) = 0.0;

    for (int j = 0; j < uncoupled_same_weight_gArr3.size(); j++)
    {
      int g1 = uncoupled_same_weight_gArr3[j].first,
          g2 = uncoupled_same_weight_gArr3[j].second;

      // act on the first state
      u3::gelfand g1_n12n11p1 = gArr1[g1];
      g1_n12n11p1.n12(g1_n12n11p1.n12() + 1);
      g1_n12n11p1.n11(g1_n12n11p1.n11() + 1);
      if (g1_n12n11p1.check())
      {
        int jj1 = g1_n12n11p1.Lambdax2(), mm1 = g1_n12n11p1.MLambdax2(),
            jj2 = gArr2[g2].Lambdax2(), mm2 = gArr2[g2].MLambdax2();

        if ((mm1 + mm2) == mm3 && std::fabs(jj1 - jj2) <= jj3 &&
            (jj1 + jj2) >= jj3)
        {
          double factor = g1_n12n11p1.e31_12();

          double cgc = cgcs.get({jj1, jj2, jj3, mm1, mm2, mm3});

          auto acc = coeffs.access(g1_n12n11p1.n12(), g1_n12n11p1.n22(),
                                   gArr2[g2].n12(), gArr2[g2].n22(),
                                   gArr3[parent_g3].n12(), gArr3[parent_g3].n22());

          for (int r = 0; r < rhomax; r++)
            E32E31[r](row, j) += coeffs.get(acc, r) * cgc * factor;
        }
      }

      u3::gelfand g1_n22n11p1 = gArr1[g1];
      g1_n22n11p1.n22(g1_n22n11p1.n22() + 1);
      g1_n22n11p1.n11(g1_n22n11p1.n11() + 1);
      if (g1_n22n11p1.check())
      {
        int jj1 = g1_n22n11p1.Lambdax2(), mm1 = g1_n22n11p1.MLambdax2(),
            jj2 = gArr2[g2].Lambdax2(), mm2 = gArr2[g2].MLambdax2();

        if ((mm1 + mm2) == mm3 && std::fabs(jj1 - jj2) <= jj3 &&
            (jj1 + jj2) >= jj3)
        {
          double factor = g1_n22n11p1.e31_22();

          double cgc = cgcs.get({jj1, jj2, jj3, mm1, mm2, mm3});

          auto acc = coeffs.access(g1_n22n11p1.n12(), g1_n22n11p1.n22(),
                                   gArr2[g2].n12(), gArr2[g2].n22(),
                                   gArr3[parent_g3].n12(), gArr3[parent_g3].n22());

          for (int r = 0; r < rhomax; r++)
            E32E31[r](row, j) += coeffs.get(acc, r) * cgc * factor;
        }
      }

      // act on the second state
      u3::gelfand g2_n12n11p1 = gArr2[g2];
      g2_n12n11p1.n12(g2_n12n11p1.n12() + 1);
      g2_n12n11p1.n11(g2_n12n11p1.n11() + 1);
      if (g2_n12n11p1.check())
      {
        int jj2 = g2_n12n11p1.Lambdax2(), mm2 = g2_n12n11p1.MLambdax2(),
            jj1 = gArr1[g1].Lambdax2(), mm1 = gArr1[g1].MLambdax2();

        if ((mm1 + mm2) == mm3 && std::fabs(jj1 - jj2) <= jj3 &&
            (jj1 + jj2) >= jj3)
        {
          double factor = g2_n12n11p1.e31_12();

          double cgc = cgcs.get({jj1, jj2, jj3, mm1, mm2, mm3});

          auto acc = coeffs.access(gArr1[g1].n12(), gArr1[g1].n22(),
                                   g2_n12n11p1.n12(), g2_n12n11p1.n22(),
                                   gArr3[parent_g3].n12(), gArr3[parent_g3].n22());

          for (int r = 0; r < rhomax; r++)
            E32E31[r](row, j) += coeffs.get(acc, r) * cgc * factor;
        }
      }

      u3::gelfand g2_n22n11p1 = gArr2[g2];
      g2_n22n11p1.n22(g2_n22n11p1.n22() + 1);
      g2_n22n11p1.n11(g2_n22n11p1.n11() + 1);
      if (g2_n22n11p1.check())
      {
        int jj2 = g2_n22n11p1.Lambdax2(), mm2 = g2_n22n11p1.MLambdax2(),
            jj1 = gArr1[g1].Lambdax2(), mm1 = gArr1[g1].MLambdax2();

        if ((mm1 + mm2) == mm3 && std::fabs(jj1 - jj2) <= jj3 &&
            (jj1 + jj2) >= jj3)
        {
          double factor = g2_n22n11p1.e31_22();

          double cgc = cgcs.get({jj1, jj2, jj3, mm1, mm2, mm3});

          auto acc = coeffs.access(gArr1[g1].n12(), gArr1[g1].n22(),
                                   g2_n22n11p1.n12(), g2_n22n11p1.n22(),
                                   gArr3[parent_g3].n12(), gArr3[parent_g3].n22());

          for (int r = 0; r < rhomax; r++)
            E32E31[r](row, j) += coeffs.get(acc, r) * cgc * factor;
        }
      }
    }
    row++;
    return;
  }

  inline void LowerWeightReducedCoeffs(const std::vector<u3::gelfand>& gArr1,
                                       const std::vector<u3::gelfand>& gArr2,
                                       const std::vector<u3::gelfand>& gArr3,
                                       int rhomax,
                                       std::vector<int>& same_weight_gArr3,
                                       WigU3U2_coeffs& coeffs)
  {
    /*
    Alternative implementation by Codex: projected E32 recurrence.
    Uses one E32 parent per daughter and sums over SU(2) CG coefficients
    to project its lowered expansion onto the desired U(2) branch, then
    divides by the output generator matrix element. Avoids the lower-slice
    QR solve, but requires a complete magnetic-state projection sum.
    Retained for comparison; Phong's E32/E31 algorithm below is active.

    if (same_weight_gArr3.empty())
      return;

    auto& cgcs = utils::cgcs();
    auto uncoupled =
        expand_to_uncoupled(gArr3[same_weight_gArr3[0]], gArr1, gArr2);

    // E32 supplies one lowered parent expansion at a time.
    Eigen::MatrixXd b(1, 1);
    std::vector<Eigen::MatrixXd> lowered(rhomax);
    for (auto& matrix : lowered)
      matrix = Eigen::MatrixXd::Zero(1, uncoupled.size());

    for (int i3 : same_weight_gArr3)
    {
      const auto& daughter = gArr3[i3];
      u3::gelfand parent = daughter;
      double factor = 0.0;

      // Both parents lie on the preceding slice. Prefer the larger matrix
      // element when both exist, to avoid division by the smaller one.
      auto candidate = daughter;
      candidate.n12(candidate.n12() + 1);
      if (candidate.check())
      {
        factor = candidate.e32_12();
        parent = candidate;
      }
      candidate = daughter;
      candidate.n22(candidate.n22() + 1);
      if (candidate.check() && candidate.e32_22() > factor)
      {
        factor = candidate.e32_22();
        parent = candidate;
      }
      assert(factor > 0.0);

      std::vector<int> target{i3};
      for (auto& matrix : lowered)
        matrix.setZero();
      int row = 0;
      E32(u3::findGelfand(parent, gArr3), row, rhomax, target, uncoupled,
          gArr1, gArr2, gArr3, b, lowered, coeffs);

      // Sum over the complete magnetic expansion of each input U(2) pair.
      // CG orthogonality removes the other daughter branch from E32.
      using ProjectedRow =
          std::pair<WigU3U2_coeffs::Accessor, Eigen::RowVectorXd>;
      std::map<std::size_t, ProjectedRow> projected;
      for (int j = 0; j < uncoupled.size(); j++)
      {
        const auto& g1 = gArr1[uncoupled[j].first];
        const auto& g2 = gArr2[uncoupled[j].second];
        auto acc = coeffs.access(g1.n12(), g1.n22(), g2.n12(), g2.n22(),
                                 daughter.n12(), daughter.n22());
        if (!acc.allowed || acc.computed)
          continue;

        auto it = projected.find(acc.row);
        if (it == projected.end())
          it = projected.emplace(acc.row, ProjectedRow{
              acc, Eigen::RowVectorXd::Zero(rhomax)}).first;

        const double cgc = cgcs.get({g1.Lambdax2(), g2.Lambdax2(),
            daughter.Lambdax2(), g1.MLambdax2(), g2.MLambdax2(),
            daughter.MLambdax2()});
        for (int r = 0; r < rhomax; r++)
          it->second.second(r) += cgc * lowered[r](0, j);
      }
      for (const auto& entry : projected)
        coeffs.set_row(entry.second.first, entry.second.second / factor);
    }
    */

    auto& cgcs = utils::cgcs();

    // Representatives already share n11 = n23 of the output irrep.
/*
    // trace states with the same [w2,w1] (z-weight)
    for (int i = 0; i < same_weight_gArr3.size(); i++)
    {
      same_weight_gArr3[i] += gArr3[same_weight_gArr3[i]].n11() -
                              gArr3[same_weight_gArr3.back()].n11();
    }
*/

    if (!same_weight_gArr3.empty())
    {
      // the coupled states having the same weight have the same expansion of
      // uncoupled states, whose indices are recorded
      std::vector<std::pair<int, int>> uncoupled_same_weight_gArr3 =
          expand_to_uncoupled(gArr3[same_weight_gArr3[0]], gArr1, gArr2);

      // matrix b is independent of outer multiplicity
      Eigen::MatrixXd b(same_weight_gArr3.size(), same_weight_gArr3.size());

      // the lowering matrix from the action of E32 and E31, which depends on
      // outer multiplicity
      std::vector<Eigen::MatrixXd> E32E31(rhomax);

      // set matrix elements to zero
      for (int r = 0; r < rhomax; r++)
      {
        E32E31[r] = Eigen::MatrixXd(same_weight_gArr3.size(),
                                    uncoupled_same_weight_gArr3.size());
        E32E31[r].setZero();
      }

      // find parent states and operators to get to lower weight states
      // (daughter states)
      std::vector<std::pair<int, int>> actOnParent;

      int row = 0;

      // loop over daughter states
      for (int i = 0; i < same_weight_gArr3.size(); i++)
      {
        u3::gelfand g3_n12p1 = gArr3[same_weight_gArr3[i]];
        g3_n12p1.n12(g3_n12p1.n12() + 1);
        if (g3_n12p1.check())
        {
          auto j = u3::findGelfand(g3_n12p1, gArr3);
          std::pair<int, int> p(0, j);
          auto it = std::find(actOnParent.begin(), actOnParent.end(), p);
          if (it == actOnParent.end())
          {
            actOnParent.push_back(p);
            E32(j, row, rhomax, same_weight_gArr3, uncoupled_same_weight_gArr3,
                gArr1, gArr2, gArr3, b, E32E31, coeffs);
            continue;
          }
        }

        u3::gelfand g3_n22p1 = gArr3[same_weight_gArr3[i]];
        g3_n22p1.n22(g3_n22p1.n22() + 1);
        if (g3_n22p1.check())
        {
          auto j = u3::findGelfand(g3_n22p1, gArr3);
          std::pair<int, int> p(0, j);
          auto it = std::find(actOnParent.begin(), actOnParent.end(), p);
          if (it == actOnParent.end())
          {
            actOnParent.push_back(p);
            E32(j, row, rhomax, same_weight_gArr3, uncoupled_same_weight_gArr3,
                gArr1, gArr2, gArr3, b, E32E31, coeffs);
            continue;
          }
        }

        u3::gelfand g3_n12n11p1 = gArr3[same_weight_gArr3[i]];
        g3_n12n11p1.n12(g3_n12n11p1.n12() + 1);
        g3_n12n11p1.n11(g3_n12n11p1.n11() + 1);
        if (g3_n12n11p1.check())
        {
          auto j = u3::findGelfand(g3_n12n11p1, gArr3);
          std::pair<int, int> p(1, j);
          auto it = std::find(actOnParent.begin(), actOnParent.end(), p);
          if (it == actOnParent.end())
          {
            actOnParent.push_back(p);
            E31(j, row, rhomax, same_weight_gArr3, uncoupled_same_weight_gArr3,
                gArr1, gArr2, gArr3, b, E32E31, coeffs);
            continue;
          }
        }

        u3::gelfand g3_n22n11p1 = gArr3[same_weight_gArr3[i]];
        g3_n22n11p1.n22(g3_n22n11p1.n22() + 1);
        g3_n22n11p1.n11(g3_n22n11p1.n11() + 1);
        if (g3_n22n11p1.check())
        {
          auto j = u3::findGelfand(g3_n22n11p1, gArr3);
          std::pair<int, int> p(1, j);
          auto it = std::find(actOnParent.begin(), actOnParent.end(), p);
          if (it == actOnParent.end())
          {
            actOnParent.push_back(p);
            E31(j, row, rhomax, same_weight_gArr3, uncoupled_same_weight_gArr3,
                gArr1, gArr2, gArr3, b, E32E31, coeffs);
            continue;
          }
        }
      }

      // std::cout << b.rows() << "," << b.cols() << std::endl;

      Eigen::ColPivHouseholderQR<Eigen::MatrixXd> factorize;
      factorize.compute(b);

      // Eigen::MatrixXd b_inverse = inverse(b);

      std::vector<Eigen::MatrixXd> coeffs_temp(rhomax);

      for (int r = 0; r < rhomax; r++)
        coeffs_temp[r] = factorize.solve(E32E31[r]);
      // coeffs_temp[r] = b_inverse * E32E31[r];

      Eigen::RowVectorXd coeffs_row(rhomax); // define here to avoid allocation

      for (int i = 0; i < same_weight_gArr3.size(); i++)
      {
        for (int j = 0; j < uncoupled_same_weight_gArr3.size(); j++)
        {
          int i1 = uncoupled_same_weight_gArr3[j].first,
              i2 = uncoupled_same_weight_gArr3[j].second,
              i3 = same_weight_gArr3[i];

          auto acc = coeffs.access(gArr1[i1].n12(), gArr1[i1].n22(), 
                                   gArr2[i2].n12(), gArr2[i2].n22(),
                                   gArr3[i3].n12(), gArr3[i3].n22());
                                       
          if (acc.computed == false)
          {
            int jj1 = gArr1[i1].Lambdax2(), mm1 = gArr1[i1].MLambdax2(),
                jj2 = gArr2[i2].Lambdax2(), mm2 = gArr2[i2].MLambdax2(),
                jj3 = gArr3[i3].Lambdax2(), mm3 = gArr3[i3].MLambdax2();

            double cgc = cgcs.get({jj1, jj2, jj3, mm1, mm2, mm3});

            //if ((mm1 + mm2) == mm3 && std::fabs(jj1 - jj2) <= jj3 &&
                //(jj1 + jj2) >= jj3)
            if (std::fabs(cgc) != 0.0)
            {             
              for (int r = 0; r < rhomax; r++)
              {
                if (std::fabs(coeffs_temp[r](i, j)) < 1e-14)
                  coeffs_row(r) = 0.0;
                else
                  coeffs_row(r) = coeffs_temp[r](i, j) / cgc;
              }

              coeffs.set_row(acc, coeffs_row);
            }
          }
        }
      }
    }

    return;
  }

  // all reduced coupling coefficients
  // u3A, u3B, u3C are all normalized prior to being passed
  inline auto WigU3U2(const u3::irrep& u3A, const u3::irrep& u3B,
                      const u3::irrep& u3C, int rhomax, int w2min,
                      const std::vector<u3::gelfand>& gArrA,
                      const std::vector<u3::gelfand>& gArrB,
                      const std::vector<u3::gelfand>& gArrC)
  {
    auto& cgcs = utils::cgcs();

    WigU3U2_coeffs coeffs(u3A, u3B, u3C, rhomax);

    u3::HighestWeightReducedCoeffs(gArrA, gArrB, gArrC, coeffs);

    int w2max = u3C.n13() + u3C.n23();
    if (w2min < w2max)
    {
      if (w2min == -1) // calculate all
        w2min = u3C.n23() + u3C.n33();

      std::vector<std::vector<int>> all_same_weight_gArrC(w2max - w2min + 1);
      for (int i = 0; i < gArrC.size(); i++)
      {
        int index = w2max - gArrC[i].n12() - gArrC[i].n22();
/*
        if (gArrC[i].n12() == gArrC[i].n11() && index >= 0 &&
            index < all_same_weight_gArrC.size())
          all_same_weight_gArrC[index].push_back(i);
*/
        // Interlacing guarantees n22 <= u3C.n23() <= n12 in every branch.
        if (gArrC[i].n11() == u3C.n23() && index >= 0 &&
            index < all_same_weight_gArrC.size())
          all_same_weight_gArrC[index].push_back(i);
      }

      for (int w2 = w2max - 1; w2 >= w2min; w2--)
      {
        u3::LowerWeightReducedCoeffs(gArrA, gArrB, gArrC, rhomax,
                                     all_same_weight_gArrC[w2max - w2],
                                     coeffs);
      }
    }
/*
    u3C.normalize();
    for (int i = 0; i < gArrC.size(); i++)
      gArrC[i].normalize();

    // once bases are normalized, coeffs needs to be as well:
    coeffs.normalize();
*/

    assert(coeffs.matrix().hasNaN() == false);

    return coeffs;
  }

  namespace detail
  {
    // True when normalized multiplicity-1 triple (A, B -> C) has a direct
    // factorial-free closed form in build_analytic_wigu3u2.
    inline bool is_analytic_wigu3u2(const u3::irrep& A, const u3::irrep& B,
                                    const u3::irrep& C)
    {
      if (is_scalar(A) || is_scalar(B) || is_scalar(C)) return true;
      if ((B.lam() == 1 && B.mu() == 0) || (B.lam() == 0 && B.mu() == 1))
        return true;
      if (A.mu() == 0 && B.mu() == 0 && A.lam() + B.lam() <= 127) return true;
      if (A.lam() == 0 && B.lam() == 0 && A.mu() + B.mu() <= 127) return true;
      return false;
    }

    // Build a normalized multiplicity-1 WigU3U2_coeffs directly from verified
    // factorial-free closed forms (scalars, Baird-Biedenharn fund/antifund,
    // two 1-row / dual 1-row irreps via a single SU(2) CG).
    inline WigU3U2_coeffs build_analytic_wigu3u2(const u3::irrep& A,
                                                 const u3::irrep& B,
                                                 const u3::irrep& C)
    {
      WigU3U2_coeffs coeffs(A, B, C, 1);

      // 1. Left or right scalar: every allowed entry is +1.
      if (is_scalar(A) || is_scalar(B))
      {
        coeffs.fill_all(1.0);
        return coeffs;
      }

      // 2. Output scalar A x A* -> (0,0): (-1)^(n23a - n22a) * sqrt((2L+1)/dim(A)).
      if (is_scalar(C))
      {
        const double inv_dim = 1.0 / static_cast<double>(A.dim());
        coeffs.for_each_row(
            [&](int n12a, int n22a, int, int, int, int, std::size_t row)
            {
              const double val =
                  sign_pow(A.n23() - n22a) *
                  std::sqrt(static_cast<double>(n12a - n22a + 1) * inv_dim);
              coeffs.set_scalar(row, val);
            });
        return coeffs;
      }

      // 3. Fundamental A x (1,0) -> C (Baird-Biedenharn hook-difference formula).
      if (B.lam() == 1 && B.mu() == 0)
      {
        const int r = (C.lam() == A.lam() + 1 && C.mu() == A.mu()) ? 1
                    : (C.lam() == A.lam() - 1 && C.mu() == A.mu() + 1) ? 2 : 3;
        const int d3 = (r == 3) ? 1 : 0;
        const double P[3] = {static_cast<double>(A.n13() + 2),
                             static_cast<double>(A.n23() + 1), 0.0};
        double den_p = 1.0;
        for (int k = 0; k < 3; ++k)
          if (k != r - 1) den_p *= std::fabs(P[r - 1] - P[k]);

        coeffs.for_each_row(
            [&](int q1, int q2, int n12b, int, int nc1, int, std::size_t row)
            {
              const double Q[2] = {static_cast<double>(q1 + 1),
                                   static_cast<double>(q2)};
              double val = 0.0;
              if (n12b == 0)
              {
                // s = 3 (subgroup U(2) unchanged; sign always +1 since r <= 3)
                const double num =
                    std::fabs(P[r - 1] - Q[0]) * std::fabs(P[r - 1] - Q[1]);
                val = std::sqrt(num / den_p);
              }
              else
              {
                const int s = (nc1 == q1 + 1 - d3) ? 1 : 2;
                const int os = 2 - s;
                double num = std::fabs(P[r - 1] - Q[os]);
                for (int k = 0; k < 3; ++k)
                  if (k != r - 1) num *= std::fabs(P[k] - Q[s - 1] - 1.0);
                const double den = den_p * std::fabs(Q[os] - Q[s - 1] - 1.0);
                const double sgn = (s < r) ? -1.0 : 1.0;
                val = sgn * std::sqrt(num / den);
              }
              coeffs.set_scalar(row, (std::fabs(val) < 1e-14) ? 0.0 : val);
            });
        return coeffs;
      }

      // 4. Antifundamental A x (0,1) -> C (Baird-Biedenharn hook-difference).
      if (B.lam() == 0 && B.mu() == 1)
      {
        const int r = (C.lam() == A.lam() - 1 && C.mu() == A.mu()) ? 1
                    : (C.lam() == A.lam() + 1 && C.mu() == A.mu() - 1) ? 2 : 3;
        const int d3 = (r == 3) ? 1 : 0;
        const double P[3] = {static_cast<double>(A.n13() + 2),
                             static_cast<double>(A.n23() + 1), 0.0};
        double den_p = 1.0;
        for (int k = 0; k < 3; ++k)
          if (k != r - 1) den_p *= std::fabs(P[r - 1] - P[k]);
        auto sgn_af = [](int rr, int ss) -> double
        {
          if (ss == rr) return 1.0;
          return (ss > rr) ? sign_pow(ss - rr) : sign_pow(rr - ss - 1);
        };

        coeffs.for_each_row(
            [&](int q1, int q2, int, int n22b, int nc1, int, std::size_t row)
            {
              const double Q[2] = {static_cast<double>(q1 + 1),
                                   static_cast<double>(q2)};
              double val = 0.0;
              if (n22b == 1)
              {
                // s = 3 (n12b = n22b = 1)
                const double num = std::fabs(P[r - 1] - Q[0] - 1.0) *
                                   std::fabs(P[r - 1] - Q[1] - 1.0);
                val = sgn_af(r, 3) * std::sqrt(num / den_p);
              }
              else
              {
                const int s = (nc1 == q1 - 1 + d3) ? 1 : 2;
                const int os = 2 - s;
                double num = std::fabs(P[r - 1] - Q[os] - 1.0);
                for (int k = 0; k < 3; ++k)
                  if (k != r - 1) num *= std::fabs(P[k] - Q[s - 1]);
                const double den = den_p * std::fabs(Q[os] - Q[s - 1] + 1.0);
                val = sgn_af(r, s) * std::sqrt(num / den);
              }
              coeffs.set_scalar(row, (std::fabs(val) < 1e-14) ? 0.0 : val);
            });
        return coeffs;
      }

      // 5. Two 1-row irreps (l1,0) x (l2,0) -> (l1+l2-2k, k): single SU(2) CG.
      auto& cgcs = utils::cgcs();
      if (A.mu() == 0 && B.mu() == 0)
      {
        const int l1 = A.lam(), l2 = B.lam(), k = C.mu();
        const int J = l1 + l2 - 2 * k;
        const int M = l1 - l2;
        coeffs.for_each_row(
            [&](int pa, int, int pb, int, int n12c, int n22c, std::size_t row)
            {
              const double cgc = cgcs.get({n12c - n22c, l1 + l2 - n12c - n22c,
                                           J, pa - pb, (l1 - pa) - (l2 - pb), M});
              coeffs.set_scalar(row, (std::fabs(cgc) < 1e-14) ? 0.0 : cgc);
            });
        return coeffs;
      }

      // 6. Two dual 1-row irreps (0,m1) x (0,m2) -> (k, m1+m2-2k).
      {
        const int m1 = A.mu(), m2 = B.mu(), k = C.lam();
        const int J = m1 + m2 - 2 * k;
        const int M = m1 - m2;
        coeffs.for_each_row(
            [&](int, int n22a, int, int n22b, int n12c, int n22c,
                std::size_t row)
            {
              const int pa = m1 - n22a, pb = m2 - n22b;
              const int n12cs = C.n13() - n22c, n22cs = C.n13() - n12c;
              const double cgc =
                  cgcs.get({n12cs - n22cs, m1 + m2 - n12cs - n22cs, J, pa - pb,
                            (m1 - pa) - (m2 - pb), M});
              const double val = sign_pow(n12c - C.n23()) * cgc;
              coeffs.set_scalar(row, (std::fabs(val) < 1e-14) ? 0.0 : val);
            });
        return coeffs;
      }
    }

    // 12-fold S_3 x Z_2 symmetry group on multiplicity-1 triples (A, B -> C),
    // generated by three exact involutions:
    //   'S' : (A, B, C) -> (B, A, C)      swap
    //   'X' : (A, B, C) -> (A, C*, B*)    crossing
    //   'K' : (A, B, C) -> (A*, B*, C*)   conjugation
    // Each op in 0..11 is encoded as up to 4 steps applied left-to-right to map
    // orig -> canon; applying the same steps in reverse maps canon -> orig.
    inline constexpr char kWig12Steps[12][4] = {
        {0, 0, 0, 0},         // 0: id      (A,  B,  C)
        {'S', 0, 0, 0},       // 1: S       (B,  A,  C)
        {'X', 0, 0, 0},       // 2: X       (A,  C*, B*)
        {'X', 'S', 0, 0},     // 3: X,S     (C*, A,  B*)
        {'S', 'X', 0, 0},     // 4: S,X     (B,  C*, A*)
        {'S', 'X', 'S', 0},   // 5: S,X,S   (C*, B,  A*)
        {'K', 0, 0, 0},       // 6: K       (A*, B*, C*)
        {'S', 'K', 0, 0},     // 7: S,K     (B*, A*, C*)
        {'X', 'K', 0, 0},     // 8: X,K     (A*, C,  B)
        {'X', 'S', 'K', 0},   // 9: X,S,K   (C,  A*, B)
        {'S', 'X', 'K', 0},   // 10: S,X,K  (B*, C,  A)
        {'S', 'X', 'S', 'K'}, // 11: S,X,S,K(C,  B*, A)
    };

    inline void apply_wigu3_triple_step(char step, u3::irrep& A, u3::irrep& B,
                                        u3::irrep& C)
    {
      if (step == 'S')
      {
        std::swap(A, B);
      }
      else if (step == 'X')
      {
        u3::irrep nB = C.conjugate(), nC = B.conjugate();
        B = nB;
        C = nC;
      }
      else if (step == 'K')
      {
        A = A.conjugate();
        B = B.conjugate();
        C = C.conjugate();
      }
    }

    struct WigU3CanonChoice
    {
      u3::irrep cA, cB, cC;
      int op; // 0 if already canonical
    };

    // Select the unique orbit-invariant canonical representative under S_3 x Z_2:
    // prefer any directly analytic orientation first, then LARGEST dim(C)
    // (putting the two smallest irreps in A and B so the HW weight space
    // expand_to_uncoupled(HW(C), A, B) and E23E12 nullspace are as small as
    // possible), then packed irrep order.
    inline WigU3CanonChoice canonicalize_wigu3_12(const u3::irrep& A,
                                                  const u3::irrep& B,
                                                  const u3::irrep& C)
    {
      auto rank = [](const u3::irrep& x, const u3::irrep& y, const u3::irrep& z)
      {
        return std::tuple<int, int, uint32_t, uint32_t, uint32_t>(
            is_analytic_wigu3u2(x, y, z) ? 0 : 1, -z.dim(), pack_su3(z),
            pack_su3(x), pack_su3(y));
      };

      u3::irrep bestA = A, bestB = B, bestC = C;
      auto best_r = rank(A, B, C);
      int best_op = 0;

      for (int op = 1; op < 12; ++op)
      {
        u3::irrep tA = A, tB = B, tC = C;
        for (int s = 0; s < 4 && kWig12Steps[op][s] != 0; ++s)
          apply_wigu3_triple_step(kWig12Steps[op][s], tA, tB, tC);
        const auto r = rank(tA, tB, tC);
        if (r < best_r)
        {
          best_r = r;
          bestA = tA;
          bestB = tB;
          bestC = tC;
          best_op = op;
        }
      }
      if (bestA == A && bestB == B && bestC == C) best_op = 0;
      return {bestA, bestB, bestC, best_op};
    }

    // Remap a multiplicity-1 canonical WigU3U2_coeffs table (cA, cB, cC) back
    // to (dstA, dstB, dstC) by applying the inverse of op in a single O(nnz) pass.
    inline WigU3U2_coeffs remap_wigu3u2_m1(const WigU3U2_coeffs& src,
                                           const u3::irrep& cA,
                                           const u3::irrep& cB,
                                           const u3::irrep& cC,
                                           const u3::irrep& dstA,
                                           const u3::irrep& dstB,
                                           const u3::irrep& dstC, int op)
    {
      WigU3U2_coeffs dst(dstA, dstB, dstC, 1);

      // Collect inverse step list (reverse order since S, X, K are involutions).
      char inv_steps[4];
      int n_steps = 0;
      for (int s = 3; s >= 0; --s)
        if (kWig12Steps[op][s] != 0) inv_steps[n_steps++] = kWig12Steps[op][s];

      // Precompute irrep sequence and constant irrep-level phase/dim factors.
      u3::irrep seqA[5], seqB[5], seqC[5];
      seqA[0] = cA;
      seqB[0] = cB;
      seqC[0] = cC;
      double const_scale = 1.0;
      for (int s = 0; s < n_steps; ++s)
      {
        seqA[s + 1] = seqA[s];
        seqB[s + 1] = seqB[s];
        seqC[s + 1] = seqC[s];
        if (inv_steps[s] == 'S')
        {
          const_scale *= phi3(seqA[s], seqB[s], seqC[s]);
        }
        else if (inv_steps[s] == 'X')
        {
          const_scale *= phi3(seqA[s], seqB[s], seqC[s]) *
                         std::sqrt(static_cast<double>(seqB[s].dim()) /
                                   static_cast<double>(seqC[s].dim()));
        }
        apply_wigu3_triple_step(inv_steps[s], seqA[s + 1], seqB[s + 1],
                                seqC[s + 1]);
      }

      src.for_each_row(
          [&](int n12a, int n22a, int n12b, int n22b, int n12c, int n22c,
              std::size_t row)
          {
            double val = src.get_scalar(row) * const_scale;
            int a1 = n12a, a2 = n22a, b1 = n12b, b2 = n22b, c1 = n12c,
                c2 = n22c;
            for (int s = 0; s < n_steps; ++s)
            {
              const char st = inv_steps[s];
              if (st == 'S')
              {
                const int la2 = a1 - a2, lb2 = b1 - b2, lc2 = c1 - c2;
                val *= sign_pow((la2 + lb2 - lc2) / 2);
                std::swap(a1, b1);
                std::swap(a2, b2);
              }
              else if (st == 'K')
              {
                const int qa = seqA[s].n23() - a2;
                const int qb = seqB[s].n23() - b2;
                const int qc = seqC[s].n23() - c2;
                val *= sign_pow(qa + qb - qc);
                const int na1 = seqA[s].n13() - a2, na2 = seqA[s].n13() - a1;
                const int nb1 = seqB[s].n13() - b2, nb2 = seqB[s].n13() - b1;
                const int nc1 = seqC[s].n13() - c2, nc2 = seqC[s].n13() - c1;
                a1 = na1; a2 = na2;
                b1 = nb1; b2 = nb2;
                c1 = nc1; c2 = nc2;
              }
              else // 'X'
              {
                const int la2 = a1 - a2, lb2 = b1 - b2, lc2 = c1 - c2;
                const int qb = seqB[s].n23() - b2;
                const int qc = seqC[s].n23() - c2;
                val *= sign_pow(qb - qc + (la2 + lb2 - lc2) / 2) *
                       std::sqrt(static_cast<double>(lc2 + 1) /
                                 static_cast<double>(lb2 + 1));
                const int nb1 = seqC[s].n13() - c2, nb2 = seqC[s].n13() - c1;
                const int nc1 = seqB[s].n13() - b2, nc2 = seqB[s].n13() - b1;
                b1 = nb1; b2 = nb2;
                c1 = nc1; c2 = nc2;
              }
            }
            const auto dacc = dst.access(a1, a2, b1, b2, c1, c2);
            assert(dacc.allowed);
            dst.set_scalar(dacc.row, (std::fabs(val) < 1e-14) ? 0.0 : val);
          });
      return dst;
    }
  } // namespace detail

  // Database of coupling coefficients
  class WigU3U2_db
  {
    using db_value_type = Eigen::RowVectorXd;
    using value_type = coeffs_t;

    // using ht_key_type = std::array<uint8_t, 6>;
    using ht_key_type = uint64_t;
    // The cache stores each computed WigU3U2_coeffs behind a shared_ptr:
    // get_coeffs hands the pointer out with a refcount bump only (no copy,
    // no lifetime hazard -- the object is immutable once computed), so hot
    // consumers (WigU3SO3/U6/Z6) visit the concurrent map once per irrep
    // triple instead of once per Gelfand-label row.
    using ht_value_type = std::shared_ptr<const WigU3U2_coeffs>;

#ifdef U3LIB_ENABLE_WIGU3U2_CACHE
    utils::Cache<ht_key_type, ht_value_type> cache_;
#endif

    inline static db_value_type* p_result_ = nullptr;
#pragma omp threadprivate(p_result_)

  public:
    static void initialize()
    {
      assert(p_result_ == nullptr);
      p_result_ = new db_value_type;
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
        p_result_ = new db_value_type;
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
    WigU3U2_db() = default;
    WigU3U2_db(const WigU3U2_db&) = delete;
    WigU3U2_db& operator=(const WigU3U2_db&) = delete;

    static ht_value_type compute(const irrep& u3a,
      const irrep& u3b, const irrep& u3c, int rhomax)
    {
      // irrep u3a(ht_key[0], ht_key[1], 0);
      // irrep u3b(ht_key[2], ht_key[3], 0);
      // irrep u3c(ht_key[4], ht_key[5], 0);

#ifdef TIME_WIGU3U2
      static std::chrono::duration<double> wigu3u2_time(0);
      static double wigu3u2_last_print = 0.0;
      auto start = std::chrono::high_resolution_clock::now();
#endif

      auto gArrA = u3::gelfandBasis(u3a);
      auto gArrB = u3::gelfandBasis(u3b);
      auto gArrC = u3::gelfandBasis(u3c);

      auto result = std::make_shared<const WigU3U2_coeffs>(
          WigU3U2(u3a, u3b, u3c, rhomax, -1, gArrA, gArrB, gArrC));

#ifdef TIME_WIGU3U2
      auto end = std::chrono::high_resolution_clock::now();
      wigu3u2_time += end - start; // duration in seconds

      // Print occasionally
      if (wigu3u2_time.count() - wigu3u2_last_print >= 10.0)
      {
        std::cout << "Accumulated WigU3U2 time: " << wigu3u2_time.count()
                  << " s\n";
        wigu3u2_last_print = wigu3u2_time.count();
      }
#endif

      return result;
    }

  public:
    // Fetch the whole coefficient table for an irrep triple: one concurrent-
    // map visit, shared-pointer handout (no copy). Returns nullptr when the
    // coupling is forbidden (rhomax == 0). Hot consumers hold the pointer and
    // resolve rows locally with find_row()/get_row().
    std::shared_ptr<const WigU3U2_coeffs> get_coeffs(
      u3::irrep u3a, u3::irrep u3b, u3::irrep u3c)
    {
      u3a.normalize();
      u3b.normalize();
      u3c.normalize();

      auto rhomax = Rho(u3a, u3b, u3c);
      if (rhomax == 0)
        return nullptr;

      std::array<utils::UInt8, 6> ht_key_safe = {
          u3a.n13(), u3a.n23(), u3b.n13(), u3b.n23(), u3c.n13(), u3c.n23()};

      ht_key_type ht_key =
        (uint64_t(ht_key_safe[0]) << 56) | (uint64_t(ht_key_safe[1]) << 48) |
        (uint64_t(ht_key_safe[2]) << 40) | (uint64_t(ht_key_safe[3]) << 32) |
        (uint64_t(ht_key_safe[4]) << 24) | (uint64_t(ht_key_safe[5]) << 16) | 0;

      std::shared_ptr<const WigU3U2_coeffs> result;

      auto compute_miss = [this, &u3a, &u3b, &u3c, rhomax]() -> ht_value_type
      {
        if (rhomax == 1)
        {
          if (detail::is_analytic_wigu3u2(u3a, u3b, u3c))
          {
            return std::make_shared<const WigU3U2_coeffs>(
                detail::build_analytic_wigu3u2(u3a, u3b, u3c));
          }
          const auto choice = detail::canonicalize_wigu3_12(u3a, u3b, u3c);
          if (choice.op != 0)
          {
            // Fetch/build the unique orbit canonical representative (acyclic
            // because choice.op == 0 for the canonical triple), then remap in
            // one O(nnz) pass.
            auto src = get_coeffs(choice.cA, choice.cB, choice.cC);
            assert(src);
            return std::make_shared<const WigU3U2_coeffs>(
                detail::remap_wigu3u2_m1(*src, choice.cA, choice.cB, choice.cC,
                                         u3a, u3b, u3c, choice.op));
          }
        }
        return compute(u3a, u3b, u3c, rhomax);
      };

#ifdef U3LIB_ENABLE_WIGU3U2_CACHE
      auto producer = [&compute_miss](ht_key_type) { return compute_miss(); };

      auto accessor = [&result](const auto& element)
      { result = element.second; };

      cache_.visit(ht_key, producer, accessor);
#else
      result = compute_miss();
#endif

      return result;
    }

    db_value_type get(
      int n13a, int n23a, int n33a, int n12a, int n22a,
      int n13b, int n23b, int n33b, int n12b, int n22b,
      int n13c, int n23c, int n33c, int n12c, int n22c)
    {
      assert(n13a >= n23a);
      assert(n23a >= n33a);
      assert(n13b >= n23b);
      assert(n23b >= n33b);
      assert(n13c >= n23c);
      assert(n23c >= n33c);

      // normalized irreps:
      irrep u3a(n13a - n33a, n23a - n33a, 0);
      irrep u3b(n13b - n33b, n23b - n33b, 0);
      irrep u3c(n13c - n33c, n23c - n33c, 0);

      // normalized labels:
      auto n12a_ = n12a - n33a;
      auto n22a_ = n22a - n33a;
      auto n12b_ = n12b - n33b;
      auto n22b_ = n22b - n33b;
      auto n12c_ = n12c - n33c;
      auto n22c_ = n22c - n33c;

      // fast pre-filter (as before, avoids triggering a compute for rows the
      // U(2) triangle rule forbids):
      if (u2::mult(n12a_ - n22a_, n12b_ - n22b_, n12c_ - n22c_) == 0)
        return db_value_type();

      auto coeffs = get_coeffs(u3a, u3b, u3c);
      if (!coeffs)   // rhomax == 0
        return db_value_type();

      auto acc = coeffs->access(n12a_, n22a_, n12b_, n22b_, n12c_, n22c_);
      if (!acc.allowed)
        return db_value_type();

      assert(acc.computed);

      db_value_type result = coeffs->get_row(acc);
      assert(result.cols() == coeffs->rhomax());

      return result;
    }

    U3U2<value_type> get_U3U2(
      int n13a, int n23a, int n33a, int n12a, int n22a,
      int n13b, int n23b, int n33b, int n12b, int n22b,
      int n13c, int n23c, int n33c, int n12c, int n22c)
    {
      db_value_type row = get(n13a, n23a, n33a, n12a, n22a,
                              n13b, n23b, n33b, n12b, n22b,
                              n13c, n23c, n33c, n12c, n22c);
      if (row.size() == 0)
        return {};

      value_type v(row.data(), row.data() + row.size());
      return U3U2<value_type>(std::move(v));
    }

    friend WigU3U2_db& wigU3U2db();

#ifdef U3LIB_ENABLE_WIGU3U2_CACHE
    void clear() { cache_.clear(); }
#else
    void clear() {}
#endif
  };

  inline WigU3U2_db& wigU3U2db()
  {
    static WigU3U2_db wigU3U2db;

    return wigU3U2db;
  }
} // namespace u3

#endif

#ifndef UTILS_NULLSPACE_SOLVER_QR_H
#define UTILS_NULLSPACE_SOLVER_QR_H

#define FIX_MULTIS_AMBIGUITY

#include <algorithm>
#include <cmath>

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include "nullspace_error.h"
#include "sparse_utils.h"

namespace utils
{
  // Unified canonicalization tolerances shared by all nullspace backends
  // (dense QR, sparse QR, and krans LOBPCG).
  inline constexpr double kRrefTol = 1e-10;
  inline constexpr double kGramSchmidtTol = 1e-12;
  inline constexpr double kSignAnchorTol = 1e-10;
  inline constexpr double kSignZeroTol = 1e-12;
  inline constexpr double kNullspaceResidualTol = 1e-11;
  inline constexpr double kSparseQrPivotTol = 1e-10;

  // Scale-aware post-solve residual limit matching LOBPCG's relative criterion:
  //   nullspace_error(A, res) < kNullspaceResidualTol * max(1.0, ||A||_F).
  template <typename T>
  inline double nullspace_residual_limit(const T& mat)
  {
    if (mat.rows() == 0 || mat.cols() == 0) return kNullspaceResidualTol;
    return kNullspaceResidualTol * std::max(1.0, mat.norm());
  }

  // Solving an upper square matrix by backward substitution
  inline Eigen::MatrixXd BackwardSubstitution(const Eigen::MatrixXd& mat,
                                              int nullity)
  {
    int row_num = mat.cols();
    int rank = row_num - nullity;

    Eigen::MatrixXd result = Eigen::MatrixXd::Zero(row_num, nullity);

    for (int i = 0; i < nullity; i++)
    {
      result(row_num - i - 1, i) = 1.0;

      for (int j = rank - 1; j >= 0; j--)
      {
        double sum = 0.0;

        for (int k = j + 1; k < row_num; k++)
          sum += mat(j, k) * result(k, i);

        if (mat(j, j) == 0.0)
          result(j, i) = 0.0;
        else
          result(j, i) = -sum / mat(j, j);
      }
    }

    return result;
  }

  // A function to perform the modified Gram-Schmidt orthonormalization -- a
  // more stable version of the traditional algorithm
  inline void GramSchmidt(Eigen::MatrixXd& mat, double tol = kGramSchmidtTol)
  {
    int col_num = mat.cols();

    for (int i = 0; i < col_num; i++)
    {
      // Orthogonalize against previous columns
      for (int j = 0; j < i; j++)
      {
        double proj = mat.col(j).dot(mat.col(i));
        mat.col(i) -= proj * mat.col(j);
      }

      // Normalize
      double n = mat.col(i).norm();

      if (n > tol) mat.col(i) /= n;
      else mat.col(i).setZero();
    }

    // traditional version:
    /*
    matMGS = mat;

    for (int j = 0; j < matMGS.cols(); j++)
    {
      // Orthogonalization
      for (int k = 0; k < j; k++)
      {
        double projection = 0.0;
        for (int i = 0; i < matMGS.rows(); i++)
          projection += matMGS(i, j) * matMGS(i, k);
        for (int i = 0; i < matMGS.rows(); i++)
          matMGS(i, j) -= projection * matMGS(i, k);
      }
      matMGS.col(j) /= matMGS.col(j).norm();
    }

    return matMGS;
    */
  }

  // Reduced row echelon form to bring row-equivalent matricies to the canonical form
  inline void ReducedRowEchelon(Eigen::MatrixXd& mat, double tol = kRrefTol)
  {
    int rows = mat.rows();
    int cols = mat.cols();

    int r = 0; // pivot row

    for (int c = 0; c < cols && r < rows; c++)
    {
      // Find pivot
      int pivot = r;
      double maxval = std::abs(mat(r,c));

      for (int i = r + 1; i < rows; i++)
      {
        double val = std::abs(mat(i, c));
        if (val > maxval)
        {
          maxval = val;
          pivot = i;
        }
      }

      // Skip if pivot ~ zero
      if (maxval < tol) continue;

      // Swap rows
      if (pivot != r) mat.row(r).swap(mat.row(pivot));

      // Normalize pivot row
      double piv = mat(r, c);
      mat.row(r) /= piv;

      // Eliminate all other rows
      for (int i = 0; i < rows; i++)
      {
        if (i == r) continue;

        double factor = mat(i, c);

        if (factor != 0.0)
        {
          mat.row(i) -= factor * mat.row(r);
          mat(i, c) = 0.0;
        }
      }

      r++;
    }

    // Clean numerical dust well below kNullspaceResidualTol (1e-11) while
    // keeping pivot selection at tol (1e-10).
    const double clean_tol = std::min(tol, 1e-13);
    mat = (mat.array().abs() < clean_tol).select(0.0, mat);
  }

  // Anchor each column sign on the first entry with |entry| > sign_tol, then
  // zero entries with |entry| <= zero_tol.
  inline void SignConvention(Eigen::MatrixXd& mat,
                             double sign_tol, double zero_tol)
  {
    for (int i = 0; i < mat.cols(); i++)
    {
      int j;
      for (j = 0; j < mat.rows(); j++)
        if (std::fabs(mat(j, i)) > sign_tol) break;

      if (j < mat.rows() && mat(j, i) < 0) mat.col(i) *= (-1.0);

      for (j = 0; j < mat.rows(); j++)
        if (std::fabs(mat(j, i)) <= zero_tol) mat(j, i) = 0.0;
    }
  }

  inline void SignConvention(Eigen::MatrixXd& mat, double tol)
  {
    SignConvention(mat, tol, tol);
  }

  inline void SignConvention(Eigen::MatrixXd& mat)
  {
    SignConvention(mat, kSignAnchorTol, kSignZeroTol);
  }

  // Canonicalize a right-nullspace basis (columns = basis vectors) identically
  // across dense QR, sparse QR, and krans LOBPCG:
  //   1. RREF on rows (mat^T) to fix multiplicity subspace ambiguity
  //   2. Modified Gram-Schmidt to orthonormalize columns
  //   3. SignConvention to anchor column signs and clean numerical noise
  inline void canonicalize_nullspace(Eigen::MatrixXd& res,
                                     double rref_tol = kRrefTol,
                                     double gs_tol = kGramSchmidtTol,
                                     double sign_tol = kSignAnchorTol,
                                     double zero_tol = kSignZeroTol)
  {
#ifdef FIX_MULTIS_AMBIGUITY
    Eigen::MatrixXd res_t = res.transpose();
    ReducedRowEchelon(res_t, rref_tol);
    res = res_t.transpose();
#endif
    GramSchmidt(res, gs_tol);
    SignConvention(res, sign_tol, zero_tol);
  }

  // Solving the null space of a rectangular matrix
  /*
  The main strategy to solve the null space of a matrix A of size m x n is as
  follows i) Apply QR decomposition on the matrix: AP = QR, ii) Matrix R has
  size m x n, thus it will be resized to n x n, iii) Solve matrix R by backward
  substitution to obtain the null space of A, iv) However, columns of A has been
  permuted, the last step is to permute the components of the null space vectors
  back by multiplying the permutation matrix P with the null space matrix.
  */
  inline Eigen::MatrixXd null_space(const Eigen::MatrixXd& mat)
  {
    if (mat.cols() == 0)
      return Eigen::MatrixXd(0, 0);
    if (mat.rows() == 0)
      return Eigen::MatrixXd::Identity(mat.cols(), mat.cols());
    if (mat.rows() == 1 && mat.cols() == 1)
    {
      if (std::fabs(mat(0, 0)) <= kSignZeroTol)
        return Eigen::MatrixXd::Identity(1, 1);
      return Eigen::MatrixXd(1, 0);
    }
    else
    {
      // Create a matrix to store the null space
      Eigen::MatrixXd nullSpace;

      // Sparse matrix solver
      if (sparsity(mat) >= 0.7)
      {
        // Convert Matrix to SparseMatrix
        Eigen::SparseMatrix<double> spar_mat = mat.sparseView();
        spar_mat.makeCompressed();

        // Create a SparseQR decomposition of the projection matrix
        Eigen::SparseQR<Eigen::SparseMatrix<double>, Eigen::COLAMDOrdering<int>>
            qr;

        // Compute the qR decomposition of the projection matrix
        qr.setPivotThreshold(kSparseQrPivotTol);
        qr.compute(spar_mat);

        // Get the upper triangular matrix and resize it to square
        Eigen::MatrixXd R(qr.matrixR());

        assert((R.rows() == mat.rows()) && (R.cols() == mat.cols()));

        if (mat.cols() > mat.rows())
        {
          R.conservativeResize(mat.cols(), mat.cols());
          R.block(mat.rows(), 0, mat.cols() - mat.rows(), mat.cols()).setZero();
        }

        // Get the nullity -- dimension of the nullspace
        int nullity = mat.cols() - qr.rank();

        nullSpace = BackwardSubstitution(R, nullity);
        nullSpace = qr.colsPermutation() * nullSpace;
      }
      else
      {
        Eigen::ColPivHouseholderQR<Eigen::MatrixXd> qr;

        // Compute the qR decomposition of the projection matrix
        // qr.setThreshold(1e-16);
        qr.compute(mat);

        // Get the upper triangular matrix and resize it to square
        Eigen::MatrixXd R(qr.matrixR().template triangularView<Eigen::Upper>());

        assert((R.rows() == mat.rows()) && (R.cols() == mat.cols()));

        if (mat.cols() > mat.rows())
        {
          R.conservativeResize(mat.cols(), mat.cols());
          R.block(mat.rows(), 0, mat.cols() - mat.rows(), mat.cols()).setZero();
        }

        // Get the nullity -- dimension of the nullspace
        int nullity = qr.dimensionOfKernel();

        nullSpace = BackwardSubstitution(R, nullity);
        nullSpace = qr.colsPermutation() * nullSpace;
      }

      canonicalize_nullspace(nullSpace);

      assert(nullspace_error(mat, nullSpace) < nullspace_residual_limit(mat));

      return nullSpace;
    }
  }

  // "direct" version for sparse input matrices
  inline Eigen::MatrixXd null_space(const Eigen::SparseMatrix<double>& mat)
  {
    if (mat.cols() == 0)
      return Eigen::MatrixXd(0, 0);
    if (mat.rows() == 0)
      return Eigen::MatrixXd::Identity(mat.cols(), mat.cols());
    if (mat.rows() == 1 && mat.cols() == 1)
    {
      if (std::fabs(mat.coeff(0, 0)) <= kSignZeroTol)
        return Eigen::MatrixXd::Identity(1, 1);
      return Eigen::MatrixXd(1, 0);
    }
    else
    {
      // Create a SparseQR decomposition of the projection matrix
      Eigen::SparseQR<Eigen::SparseMatrix<double>, Eigen::COLAMDOrdering<int>>
          qr;

      // Compute the qR decomposition of the projection matrix
      qr.setPivotThreshold(kSparseQrPivotTol);
      qr.compute(mat);

      // Get the upper triangular matrix and resize it to square
      Eigen::MatrixXd R(qr.matrixR());

      assert((R.rows() == mat.rows()) && (R.cols() == mat.cols()));

      if (mat.cols() > mat.rows())
      {
        R.conservativeResize(mat.cols(), mat.cols());
        R.block(mat.rows(), 0, mat.cols() - mat.rows(), mat.cols()).setZero();
      }

      // Get the nullity -- dimension of the nullspace
      int nullity = mat.cols() - qr.rank();

      Eigen::MatrixXd res = BackwardSubstitution(R, nullity);
      res = qr.colsPermutation() * res;

      canonicalize_nullspace(res);
      
      assert(nullspace_error(mat, res) < nullspace_residual_limit(mat));

      return res;
    }
  }
} // namespace utils

#endif

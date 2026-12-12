#pragma once

#include "checked_size.hpp"

#include <cassert>
#include <cstddef>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace qmomkit::internal
{

class DenseMatrix
{
public:
    DenseMatrix(const std::size_t rows, const std::size_t cols) : rows_(rows), cols_(cols), values_(storage_size(rows, cols), 0.0) {}

    [[nodiscard]] std::size_t rows() const noexcept
    {
        return rows_;
    }

    [[nodiscard]] std::size_t cols() const noexcept
    {
        return cols_;
    }

    double& operator()(const std::size_t row, const std::size_t col)
    {
        assert(row < rows_);
        assert(col < cols_);
        const std::size_t index = row * cols_ + col;
        assert(index < values_.size());
        return values_[index];
    }

    double operator()(const std::size_t row, const std::size_t col) const
    {
        assert(row < rows_);
        assert(col < cols_);
        const std::size_t index = row * cols_ + col;
        assert(index < values_.size());
        return values_[index];
    }

private:
    [[nodiscard]] static std::size_t storage_size(const std::size_t rows, const std::size_t cols)
    {
        const std::optional<std::size_t> size = checked_size_multiply(rows, cols);
        if (!size.has_value())
        {
            throw std::length_error("DenseMatrix storage dimensions overflow size_t.");
        }
        return *size;
    }

    std::size_t rows_;
    std::size_t cols_;
    std::vector<double> values_;
};

struct LinearSolveResult
{
    DenseMatrix solution;
    bool success = true;
    std::string message;
};

struct EigenDecomposition
{
    std::vector<double> eigenvalues;
    DenseMatrix eigenvectors;
    // False when the rotation budget ran out before every off-diagonal entry
    // met the tolerance; the eigenpairs are then only approximate.
    bool converged = true;
};

// The solver first scales the matrix by the power of two that places its
// largest entry in [1, 2), so `tolerance` bounds the off-diagonal entries
// relative to the largest entry and the result does not depend on the
// matrix's overall magnitude. The default stops at machine precision, which
// the quadratic convergence of the final rotations reaches at almost no extra
// cost. `max_rotations` limits the number of single pair rotations; zero
// selects 10 n^2, five times what classical Jacobi was measured to need
// (under 2 n^2 for tridiagonal Jacobi and dense Hankel matrices).
struct JacobiOptions
{
    double tolerance = std::numeric_limits<double>::epsilon();
    std::size_t max_rotations = 0;
};

// The eigenvalues of a symmetric tridiagonal matrix in ascending order, with
// the first component of each normalized eigenvector in the same order. The
// Gauss rule of a Jacobi matrix needs no other part of the eigenvectors: its
// weights are m0 times the squared first components (Golub & Welsch, 1969).
struct TridiagonalEigen
{
    std::vector<double> eigenvalues;
    std::vector<double> first_components;
    // False when the input holds a non-finite entry, in which case both
    // vectors are empty, or when the iteration budget ran out. The values are
    // then not usable. A converged eigenvalue can still overflow for entries
    // near the largest double, so callers check the values for finiteness.
    bool converged = true;
};

// `max_iterations` limits the number of QL steps on the whole matrix, and zero
// selects 30 n for a matrix of size n. The shifted iteration needed at most
// 2.61 n steps on random matrices and on the continued Jacobi matrices of
// GQMOM, and about n on matrices graded over up to 47 orders of magnitude,
// where one eigenvalue can take many steps while the rest of the matrix
// splits off.
struct QlOptions
{
    std::size_t max_iterations = 0;
};

[[nodiscard]] double matrix_infinity_norm(const DenseMatrix& matrix);

[[nodiscard]] LinearSolveResult solve_dense(DenseMatrix matrix, DenseMatrix rhs, double singular_tolerance, const std::string& singular_message);

[[nodiscard]] DenseMatrix make_identity(std::size_t n);

[[nodiscard]] double residual_norm(const DenseMatrix& matrix, const DenseMatrix& solution, const DenseMatrix& rhs);

[[nodiscard]] double condition_estimate(const DenseMatrix& matrix, double singular_tolerance);

[[nodiscard]] EigenDecomposition symmetric_jacobi_eigen(DenseMatrix matrix, const JacobiOptions& options);

// Implicit QL iteration with Wilkinson shifts on the symmetric tridiagonal
// matrix with the given diagonal (n entries) and off-diagonal (n - 1 entries).
// The iteration updates only the first components of the eigenvectors, so its
// memory grows as n and its time as about n^2.
[[nodiscard]] TridiagonalEigen tridiagonal_ql_eigen(const std::vector<double>& diagonal, const std::vector<double>& off_diagonal,
                                                    const QlOptions& options);

} // namespace qmomkit::internal

// The internal tridiagonal QL eigensolver on graded Jacobi matrices, whose
// entries grow down the diagonal as those of the gamma and lognormal
// continuations of GQMOM do.
//
// How the reference is constructed
//   tridiagonal_ql_graded.py builds the Gauss-Laguerre matrix with alpha = 0
//   for n = 40 and 101, and the Stieltjes-Wigert matrices of the lognormal
//   moments (Fox, Laurent & Passalacqua 2023, eq. 28) for eta = 9/8 with
//   n = 101, eta = 5/4 with n = 60 and eta = 2 with n = 40, whose diagonals
//   span up to 1e47. The entries are rounded to double, and the eigenvalues and
//   the magnitudes of the first eigenvector components of those doubles are
//   computed with mpmath at 100 digits and checked against a second run at
//   130 digits. The script writes tridiagonal_ql_graded.inc.
//
// Assumptions
//   The matrices are symmetric, tridiagonal and positive definite, so every
//   eigenvalue is positive and has a relative error. The first components of
//   the Stieltjes-Wigert matrices fall to 1e-1065, far below double range, so
//   only those of magnitude at least 1e-20, which give the weights down to
//   1e-40, are compared.
//
// Error metric
//   Every eigenvalue and every compared first component relative to its own
//   reference value. An error bound of eps times the norm of the matrix,
//   which a stable eigensolver guarantees in general, allows a relative error
//   of about 6e-12 in the smallest eigenvalue of the Laguerre matrix with
//   n = 101 and of more than 1e31 in that of the Stieltjes-Wigert matrix with
//   eta = 2. The metric therefore asks for more than such a bound guarantees,
//   namely for the accuracy that the QL orientation gives on matrices that
//   grow down the diagonal.
//
// Why the tolerances are appropriate
//   The largest errors observed with Apple clang and with GCC 12 and 16, each
//   at -O0 and -O2, are 3.9e-13 for the eigenvalues and for the first
//   components, against a tolerance of 1e-12. The three smallest eigenvalues
//   of the Laguerre matrix with n = 40 are accurate to at most 4.6e-14 in the
//   QL orientation and to no better than 4.1e-13 in the reversed (QR)
//   orientation in the same builds, so the tolerance of 1.5e-13 separates the
//   two.
//
// How to reproduce
//   python3 tests/verification/qmom/tridiagonal_ql_graded.py regenerates the
//   references in about a minute, and
//   ctest -R verification_tridiagonal_ql_graded runs the cases.

#include "internal/linear_algebra.hpp"
#include "test_case_dispatch.hpp"

#include <cassert>
#include <cmath>
#include <cstddef>
#include <vector>

namespace
{

struct GradedMatrix
{
    const char* name;
    std::vector<double> diagonal;
    std::vector<double> off_diagonal;
    std::vector<double> eigenvalues;
    std::vector<double> first_components;
};

#include "tridiagonal_ql_graded.inc"

constexpr double smallest_compared_component = 1.0e-20;

double relative_error(const double value, const double reference)
{
    return std::abs(value - reference) / std::abs(reference);
}

// Every eigenvalue and every first component of magnitude at least 1e-20 is
// accurate relative to its own reference value, with the default iteration
// budget.
void test_graded_matrices_are_resolved_relative_to_each_value()
{
    for (const GradedMatrix& matrix : graded_matrices)
    {
        const qmomkit::internal::TridiagonalEigen result = qmomkit::internal::tridiagonal_ql_eigen(matrix.diagonal, matrix.off_diagonal, {});
        assert(result.converged);
        for (std::size_t i = 0; i < matrix.eigenvalues.size(); ++i)
        {
            assert(relative_error(result.eigenvalues[i], matrix.eigenvalues[i]) <= 1.0e-12);
            if (matrix.first_components[i] >= smallest_compared_component)
            {
                assert(relative_error(std::abs(result.first_components[i]), matrix.first_components[i]) <= 1.0e-12);
            }
        }
    }
}

// The QL iteration deflates from the top of the matrix, where a matrix that
// grows down the diagonal holds its smallest entries, so the smallest
// eigenvalues keep their relative accuracy. The three smallest eigenvalues of
// the Laguerre matrix with n = 40 are within 1.5e-13 of their references.
void test_smallest_eigenvalues_of_a_growing_matrix_are_accurate()
{
    const GradedMatrix& matrix = graded_matrices.front();
    const qmomkit::internal::TridiagonalEigen result = qmomkit::internal::tridiagonal_ql_eigen(matrix.diagonal, matrix.off_diagonal, {});
    assert(result.converged);
    for (std::size_t i = 0; i < 3; ++i)
    {
        assert(relative_error(result.eigenvalues[i], matrix.eigenvalues[i]) <= 1.5e-13);
    }
}

// Scaling the most graded matrix by 2^-1000 or 2^800 keeps its entries in the
// normal double range, but the squares of its entries would leave that range.
// The solver first scales the matrix to a largest entry in [1, 2), so the
// eigenvalues scale exactly and the first components do not change.
void test_graded_matrices_scale_exactly_by_extreme_powers_of_two()
{
    const GradedMatrix& matrix = graded_matrices.back();
    const qmomkit::internal::TridiagonalEigen reference = qmomkit::internal::tridiagonal_ql_eigen(matrix.diagonal, matrix.off_diagonal, {});
    assert(reference.converged);
    for (const int exponent : {-1000, 800})
    {
        std::vector<double> diagonal = matrix.diagonal;
        std::vector<double> off_diagonal = matrix.off_diagonal;
        for (double& value : diagonal)
        {
            value = std::ldexp(value, exponent);
        }
        for (double& value : off_diagonal)
        {
            value = std::ldexp(value, exponent);
        }
        const qmomkit::internal::TridiagonalEigen scaled = qmomkit::internal::tridiagonal_ql_eigen(diagonal, off_diagonal, {});
        assert(scaled.converged);
        for (std::size_t i = 0; i < diagonal.size(); ++i)
        {
            assert(scaled.eigenvalues[i] == std::ldexp(reference.eigenvalues[i], exponent));
            assert(scaled.first_components[i] == reference.first_components[i]);
        }
    }
}

} // namespace

int main(const int argc, char** argv)
{
    return qmomkit::test::dispatch_test_case(
        argc, argv,
        {
            {"graded_matrices_are_resolved_relative_to_each_value", test_graded_matrices_are_resolved_relative_to_each_value},
            {"smallest_eigenvalues_of_a_growing_matrix_are_accurate", test_smallest_eigenvalues_of_a_growing_matrix_are_accurate},
            {"graded_matrices_scale_exactly_by_extreme_powers_of_two", test_graded_matrices_scale_exactly_by_extreme_powers_of_two},
        });
}

#include "internal/linear_algebra.hpp"

#include "test_case_dispatch.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <limits>
#include <random>
#include <vector>

namespace
{

using qmomkit::internal::DenseMatrix;
using qmomkit::internal::EigenDecomposition;
using qmomkit::internal::TridiagonalEigen;

constexpr double epsilon = std::numeric_limits<double>::epsilon();

DenseMatrix make_matrix(const std::vector<std::vector<double>>& rows)
{
    DenseMatrix matrix(rows.size(), rows.size());
    for (std::size_t row = 0; row < rows.size(); ++row)
    {
        assert(rows[row].size() == rows.size());
        for (std::size_t col = 0; col < rows.size(); ++col)
        {
            matrix(row, col) = rows[row][col];
        }
    }
    return matrix;
}

// The default options, which the Wheeler inversion and the realizability
// check use.
EigenDecomposition eigen(const DenseMatrix& matrix)
{
    return qmomkit::internal::symmetric_jacobi_eigen(matrix, {});
}

// Jacobi matrix of the Legendre polynomials: zero diagonal and off-diagonal
// sqrt(beta_k) = k / sqrt(4k^2 - 1), from the monic recurrence coefficient
// beta_k = k^2 / (4k^2 - 1). Its eigenvalues are the Gauss-Legendre nodes on
// [-1, 1], and 2 v_0i^2 are the weights, because the Legendre weight function
// has total mass 2.
DenseMatrix legendre_jacobi_matrix(const std::size_t n)
{
    DenseMatrix matrix(n, n);
    for (std::size_t k = 1; k < n; ++k)
    {
        const double kk = static_cast<double>(k);
        const double off_diagonal = kk / std::sqrt(4.0 * kk * kk - 1.0);
        matrix(k - 1, k) = off_diagonal;
        matrix(k, k - 1) = off_diagonal;
    }
    return matrix;
}

std::vector<double> legendre_weights(const EigenDecomposition& decomposition)
{
    std::vector<double> weights;
    for (std::size_t node = 0; node < decomposition.eigenvalues.size(); ++node)
    {
        weights.push_back(2.0 * decomposition.eigenvectors(0, node) * decomposition.eigenvectors(0, node));
    }
    return weights;
}

double infinity_norm(const DenseMatrix& matrix)
{
    return qmomkit::internal::matrix_infinity_norm(matrix);
}

// max_j || A v_j - lambda_j v_j ||_inf: every column must be an eigenvector
// of the eigenvalue at the same position.
double eigen_residual(const DenseMatrix& matrix, const EigenDecomposition& decomposition)
{
    const std::size_t n = matrix.rows();
    double residual = 0.0;
    for (std::size_t col = 0; col < n; ++col)
    {
        for (std::size_t row = 0; row < n; ++row)
        {
            double product = 0.0;
            for (std::size_t k = 0; k < n; ++k)
            {
                product += matrix(row, k) * decomposition.eigenvectors(k, col);
            }
            const double entry_residual = std::abs(product - decomposition.eigenvalues[col] * decomposition.eigenvectors(row, col));
            if (std::isnan(entry_residual) || entry_residual > residual)
            {
                residual = entry_residual;
            }
        }
    }
    return residual;
}

// max_ij |(V^T V - I)_ij|: the eigenvectors must be orthonormal.
double orthogonality_error(const EigenDecomposition& decomposition)
{
    const std::size_t n = decomposition.eigenvalues.size();
    double error = 0.0;
    for (std::size_t i = 0; i < n; ++i)
    {
        for (std::size_t j = 0; j < n; ++j)
        {
            double product = 0.0;
            for (std::size_t k = 0; k < n; ++k)
            {
                product += decomposition.eigenvectors(k, i) * decomposition.eigenvectors(k, j);
            }
            const double entry_error = std::abs(product - (i == j ? 1.0 : 0.0));
            if (std::isnan(entry_error) || entry_error > error)
            {
                error = entry_error;
            }
        }
    }
    return error;
}

// A backward-stable symmetric eigen solver leaves a residual and an
// orthogonality error of order n * epsilon relative to the matrix norm; the
// factor 16 leaves room for the accumulated rotations.
void assert_valid_decomposition(const DenseMatrix& matrix, const EigenDecomposition& decomposition)
{
    const std::size_t n = matrix.rows();
    const double tolerance = 16.0 * static_cast<double>(n) * epsilon;
    assert(decomposition.converged);
    assert(decomposition.eigenvalues.size() == n);
    assert(decomposition.eigenvectors.rows() == n);
    assert(decomposition.eigenvectors.cols() == n);
    assert(std::is_sorted(decomposition.eigenvalues.begin(), decomposition.eigenvalues.end()));
    assert(eigen_residual(matrix, decomposition) <= tolerance * infinity_norm(matrix));
    assert(orthogonality_error(decomposition) <= tolerance);
}

void assert_near(const double actual, const double expected, const double tolerance)
{
    assert(std::abs(actual - expected) <= tolerance);
}

// A 2 x 2 symmetric matrix [[a, b], [b, c]] has the eigenvalues
// (a + c) / 2 -/+ sqrt(((a - c) / 2)^2 + b^2). The solver diagonalizes it with
// one rotation, so the eigenvalues are accurate to a few rounding errors of
// the matrix norm.
void test_two_by_two_matrices_match_the_closed_form()
{
    const std::vector<std::vector<double>> entries{{2.0, 1.0, 3.0}, {1.0, 0.5, -4.0}, {0.0, 1.0, 0.0}, {3.0, 2.0, 3.0}, {-1.0e3, 7.0, 2.5e3}};
    for (const std::vector<double>& abc : entries)
    {
        const double a = abc[0];
        const double b = abc[1];
        const double c = abc[2];
        const DenseMatrix matrix = make_matrix({{a, b}, {b, c}});
        const EigenDecomposition decomposition = eigen(matrix);

        const double centre = 0.5 * (a + c);
        const double radius = std::hypot(0.5 * (a - c), b);
        const double tolerance = 8.0 * epsilon * infinity_norm(matrix);
        assert_near(decomposition.eigenvalues[0], centre - radius, tolerance);
        assert_near(decomposition.eigenvalues[1], centre + radius, tolerance);
        assert_valid_decomposition(matrix, decomposition);
    }
}

// A diagonal matrix is already diagonal: the eigenvalues are its diagonal in
// ascending order and the eigenvectors are the matching unit vectors, exactly.
void test_diagonal_matrix_is_returned_sorted_and_exact()
{
    const std::vector<double> diagonal{3.0, -1.0, 2.0, 0.5};
    DenseMatrix matrix(diagonal.size(), diagonal.size());
    for (std::size_t i = 0; i < diagonal.size(); ++i)
    {
        matrix(i, i) = diagonal[i];
    }
    const EigenDecomposition decomposition = eigen(matrix);

    assert(decomposition.eigenvalues == (std::vector<double>{-1.0, 0.5, 2.0, 3.0}));
    const std::vector<std::size_t> original_position{1, 3, 2, 0};
    for (std::size_t col = 0; col < diagonal.size(); ++col)
    {
        for (std::size_t row = 0; row < diagonal.size(); ++row)
        {
            assert(decomposition.eigenvectors(row, col) == (row == original_position[col] ? 1.0 : 0.0));
        }
    }
}

// [[2, 1, 1], [1, 2, 1], [1, 1, 2]] = I + J has the eigenvalues 1, 1, 4. A
// repeated eigenvalue has no unique eigenvectors, so the residual and the
// orthogonality are checked instead.
void test_repeated_eigenvalue_gives_an_orthonormal_basis()
{
    const DenseMatrix matrix = make_matrix({{2.0, 1.0, 1.0}, {1.0, 2.0, 1.0}, {1.0, 1.0, 2.0}});
    const EigenDecomposition decomposition = eigen(matrix);

    const double tolerance = 16.0 * epsilon * infinity_norm(matrix);
    assert_near(decomposition.eigenvalues[0], 1.0, tolerance);
    assert_near(decomposition.eigenvalues[1], 1.0, tolerance);
    assert_near(decomposition.eigenvalues[2], 4.0, tolerance);
    assert_valid_decomposition(matrix, decomposition);
}

struct GaussLegendreRule
{
    std::vector<double> nodes;
    std::vector<double> weights;
};

// Gauss-Legendre nodes for two to five nodes are the roots of P_n, which have
// closed forms up to P_5, and the weights are 2 / ((1 - x^2) P_n'(x)^2).
std::vector<GaussLegendreRule> closed_form_gauss_legendre_rules()
{
    const double s65 = std::sqrt(6.0 / 5.0);
    const double s107 = std::sqrt(10.0 / 7.0);
    const double s30 = std::sqrt(30.0);
    const double s70 = std::sqrt(70.0);
    return {
        {{-1.0 / std::sqrt(3.0), 1.0 / std::sqrt(3.0)}, {1.0, 1.0}},
        {{-std::sqrt(0.6), 0.0, std::sqrt(0.6)}, {5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0}},
        {{-std::sqrt(3.0 / 7.0 + 2.0 / 7.0 * s65), -std::sqrt(3.0 / 7.0 - 2.0 / 7.0 * s65), std::sqrt(3.0 / 7.0 - 2.0 / 7.0 * s65),
          std::sqrt(3.0 / 7.0 + 2.0 / 7.0 * s65)},
         {(18.0 - s30) / 36.0, (18.0 + s30) / 36.0, (18.0 + s30) / 36.0, (18.0 - s30) / 36.0}},
        {{-std::sqrt(5.0 + 2.0 * s107) / 3.0, -std::sqrt(5.0 - 2.0 * s107) / 3.0, 0.0, std::sqrt(5.0 - 2.0 * s107) / 3.0,
          std::sqrt(5.0 + 2.0 * s107) / 3.0},
         {(322.0 - 13.0 * s70) / 900.0, (322.0 + 13.0 * s70) / 900.0, 128.0 / 225.0, (322.0 + 13.0 * s70) / 900.0, (322.0 - 13.0 * s70) / 900.0}}};
}

// The rules must be recovered from the Jacobi matrix of the Legendre
// polynomials.
void test_gauss_legendre_nodes_and_weights_match_the_closed_form()
{
    for (const GaussLegendreRule& rule : closed_form_gauss_legendre_rules())
    {
        const std::size_t n = rule.nodes.size();
        const DenseMatrix matrix = legendre_jacobi_matrix(n);
        const EigenDecomposition decomposition = eigen(matrix);
        const std::vector<double> computed_weights = legendre_weights(decomposition);

        for (std::size_t node = 0; node < n; ++node)
        {
            assert_near(decomposition.eigenvalues[node], rule.nodes[node], 1.0e-14);
            assert_near(computed_weights[node], rule.weights[node], 1.0e-14);
        }
        assert_valid_decomposition(matrix, decomposition);
    }
}

DenseMatrix scaled(const DenseMatrix& matrix, const double factor)
{
    DenseMatrix result = matrix;
    for (std::size_t row = 0; row < matrix.rows(); ++row)
    {
        for (std::size_t col = 0; col < matrix.cols(); ++col)
        {
            result(row, col) = matrix(row, col) * factor;
        }
    }
    return result;
}

// The solver scales every matrix by a power of two before it rotates, which is
// exact, so a matrix multiplied by a power of two goes through the same
// rotations: its eigenvalues are exactly the scaled ones and its eigenvectors
// are identical.
void test_power_of_two_scaling_gives_exactly_scaled_results()
{
    const DenseMatrix matrix = legendre_jacobi_matrix(8);
    const EigenDecomposition reference = eigen(matrix);
    for (const int exponent : {-600, -60, 60, 600})
    {
        const EigenDecomposition decomposition = eigen(scaled(matrix, std::ldexp(1.0, exponent)));
        assert(decomposition.converged);
        for (std::size_t col = 0; col < 8; ++col)
        {
            assert(decomposition.eigenvalues[col] == std::ldexp(reference.eigenvalues[col], exponent));
            for (std::size_t row = 0; row < 8; ++row)
            {
                assert(decomposition.eigenvectors(row, col) == reference.eigenvectors(row, col));
            }
        }
    }
}

// The convergence test is relative to the largest entry, so matrices far
// smaller or larger than one are diagonalized as accurately as at unit scale.
// Scaling by a power of ten rounds the entries, which moves the nodes by a few
// rounding errors.
void test_small_and_large_matrices_are_diagonalized_accurately()
{
    for (const double scale : {1.0e-20, 1.0e-8, 1.0e8, 1.0e20})
    {
        for (const GaussLegendreRule& rule : closed_form_gauss_legendre_rules())
        {
            const std::size_t n = rule.nodes.size();
            const DenseMatrix matrix = scaled(legendre_jacobi_matrix(n), scale);
            const EigenDecomposition decomposition = eigen(matrix);
            const std::vector<double> computed_weights = legendre_weights(decomposition);

            for (std::size_t node = 0; node < n; ++node)
            {
                assert_near(decomposition.eigenvalues[node] / scale, rule.nodes[node], 1.0e-14);
                assert_near(computed_weights[node], rule.weights[node], 1.0e-14);
            }
            assert_valid_decomposition(matrix, decomposition);
        }
    }
}

// A rotation budget smaller than classical Jacobi needs is reported instead of
// returning the partly diagonalized matrix as a result.
void test_exhausted_rotation_budget_is_reported()
{
    const DenseMatrix matrix = legendre_jacobi_matrix(16);
    assert(!qmomkit::internal::symmetric_jacobi_eigen(matrix, {std::numeric_limits<double>::epsilon(), 10}).converged);
    assert(qmomkit::internal::symmetric_jacobi_eigen(matrix, {}).converged);
}

// An n-node Gauss-Legendre rule integrates every polynomial of degree up to
// 2n - 1 exactly: sum_i w_i x_i^k = 2 / (k + 1) for even k and 0 for odd k.
// This checks the nodes and the first eigenvector row together, for up to
// forty nodes, against that exact integral. Classical Jacobi needs about
// 2 n^2 rotations, so the forty-node rule also checks that the default
// rotation budget grows fast enough with n.
void test_gauss_legendre_rules_integrate_polynomials_exactly()
{
    for (std::size_t n = 2; n <= 40; ++n)
    {
        const DenseMatrix matrix = legendre_jacobi_matrix(n);
        const EigenDecomposition decomposition = eigen(matrix);
        const std::vector<double> weights = legendre_weights(decomposition);

        for (std::size_t k = 0; k <= 2 * n - 1; ++k)
        {
            double integral = 0.0;
            for (std::size_t node = 0; node < n; ++node)
            {
                integral += weights[node] * std::pow(decomposition.eigenvalues[node], static_cast<double>(k));
            }
            const double exact = k % 2 == 0 ? 2.0 / static_cast<double>(k + 1) : 0.0;
            // The weighted sum of 2n bounded terms carries a few rounding
            // errors per term; measured errors stay below 1e-14.
            assert_near(integral, exact, 1.0e-13);
        }
        // The nodes are symmetric about zero.
        for (std::size_t node = 0; node < n; ++node)
        {
            assert_near(decomposition.eigenvalues[node], -decomposition.eigenvalues[n - 1 - node], 1.0e-14);
        }
        assert_valid_decomposition(matrix, decomposition);
    }
}

// The tridiagonal QL solver with its default options, which GQMOM uses.
TridiagonalEigen ql(const std::vector<double>& diagonal, const std::vector<double>& off_diagonal)
{
    return qmomkit::internal::tridiagonal_ql_eigen(diagonal, off_diagonal, {});
}

// The infinity norm of the symmetric tridiagonal matrix.
double tridiagonal_norm(const std::vector<double>& diagonal, const std::vector<double>& off_diagonal)
{
    double norm = 0.0;
    for (std::size_t i = 0; i < diagonal.size(); ++i)
    {
        double row = std::abs(diagonal[i]);
        if (i > 0)
        {
            row += std::abs(off_diagonal[i - 1]);
        }
        if (i + 1 < diagonal.size())
        {
            row += std::abs(off_diagonal[i]);
        }
        norm = std::max(norm, row);
    }
    return norm;
}

// A uniform value in [-1, 1) from the raw output of the generator, which the
// standard fixes, unlike the distributions of <random>.
double symmetric_uniform(std::mt19937_64& generator)
{
    return (2.0 * static_cast<double>(generator() >> 11U) * 0x1.0p-53) - 1.0;
}

struct Tridiagonal
{
    std::vector<double> diagonal;
    std::vector<double> off_diagonal;
};

// A random tridiagonal matrix of size 2 to 40 with entries in [-1, 1).
Tridiagonal random_tridiagonal(std::mt19937_64& generator)
{
    const std::size_t n = 2 + static_cast<std::size_t>(0.5 * (symmetric_uniform(generator) + 1.0) * 39.0);
    Tridiagonal matrix{std::vector<double>(n), std::vector<double>(n - 1)};
    for (double& value : matrix.diagonal)
    {
        value = symmetric_uniform(generator);
    }
    for (double& value : matrix.off_diagonal)
    {
        value = symmetric_uniform(generator);
    }
    return matrix;
}

// Checks the eigenvalues of [a b; b c] in ascending order and the squared
// first components of their eigenvectors against the closed form. The
// eigenvector of the eigenvalue lambda is proportional to (b, lambda - a).
void assert_two_by_two(const double a, const double b, const double c)
{
    const TridiagonalEigen result = ql({a, c}, {b});
    assert(result.converged);
    const double mean = 0.5 * (a + c);
    const double radius = std::sqrt((0.25 * (a - c) * (a - c)) + (b * b));
    const std::vector<double> eigenvalues{mean - radius, mean + radius};
    const double scale = std::abs(a) + std::abs(b) + std::abs(c);
    for (std::size_t i = 0; i < 2; ++i)
    {
        const double offset = eigenvalues[i] - a;
        const double squared_first_component = b * b / ((b * b) + (offset * offset));
        assert_near(result.eigenvalues[i], eigenvalues[i], 4.0 * epsilon * scale);
        assert_near(result.first_components[i] * result.first_components[i], squared_first_component, 4.0 * epsilon);
    }
}

// A matrix of size 1 is its own eigenvalue with first component 1, and the
// eigenvalues and squared first components of a matrix of size 2 follow in
// closed form, including equal diagonal entries and a negative off-diagonal.
void test_ql_matrices_of_size_one_and_two_match_the_closed_form()
{
    const TridiagonalEigen single = ql({-2.5}, {});
    assert(single.converged);
    assert(single.eigenvalues == std::vector<double>{-2.5});
    assert(std::abs(single.first_components[0]) == 1.0);

    assert_two_by_two(1.0, 0.5, 3.0);
    assert_two_by_two(3.0, -0.5, 1.0);
    assert_two_by_two(2.0, 1.0, 2.0);
    assert_two_by_two(-1.0e-3, 2.0e-4, 5.0);
}

// A diagonal matrix is returned exactly, sorted, with first component 1 at
// the first diagonal entry and 0 elsewhere. A zero off-diagonal entry splits
// the matrix into two blocks: the eigenvalues of the lower block have first
// component exactly 0, and those of the upper block follow from it alone.
void test_ql_diagonal_and_split_matrices()
{
    const TridiagonalEigen diagonal = ql({3.0, -1.0, 2.0}, {0.0, 0.0});
    assert(diagonal.converged);
    assert(diagonal.eigenvalues == (std::vector<double>{-1.0, 2.0, 3.0}));
    assert(diagonal.first_components == (std::vector<double>{0.0, 0.0, 1.0}));

    // Upper block [2 1; 1 3], lower block [-1 0.5; 0.5 4].
    const TridiagonalEigen split = ql({2.0, 3.0, -1.0, 4.0}, {1.0, 0.0, 0.5});
    assert(split.converged);
    const double upper_radius = std::sqrt(0.25 + 1.0);
    const double lower_radius = std::sqrt(6.25 + 0.25);
    const std::vector<double> upper{2.5 - upper_radius, 2.5 + upper_radius};
    const std::vector<double> lower{1.5 - lower_radius, 1.5 + lower_radius};
    // Ascending: lower[0], upper[0], upper[1], lower[1].
    const std::vector<double> expected{lower[0], upper[0], upper[1], lower[1]};
    // 4.5 is the infinity norm of the matrix.
    for (std::size_t i = 0; i < 4; ++i)
    {
        assert_near(split.eigenvalues[i], expected[i], 8.0 * epsilon * 4.5);
    }
    assert(split.first_components[0] == 0.0);
    assert(split.first_components[3] == 0.0);
    for (std::size_t i = 1; i < 3; ++i)
    {
        const double offset = split.eigenvalues[i] - 2.0;
        assert_near(split.first_components[i] * split.first_components[i], 1.0 / (1.0 + (offset * offset)), 8.0 * epsilon);
    }
}

// The matrix with constant diagonal a and constant off-diagonal sqrt(b) has
// the eigenvalues a + 2 sqrt(b) cos(j pi / (n + 1)) and the squared first
// components 2 / (n + 1) sin^2(j pi / (n + 1)), j = 1, ..., n, the Gauss rule
// of the Chebyshev polynomials of the second kind. The largest errors up to
// n = 101, measured with Apple clang and GCC 12 and 16, each at -O0 and -O2,
// are 3.8e-15 of the norm for the eigenvalues and 2.4e-15 for the squared
// first components, against a tolerance of 2e-14 for both.
void test_ql_constant_coefficient_matrices_match_the_closed_form()
{
    const double a = 0.5;
    const double b = 0.3;
    const double pi = std::acos(-1.0);
    for (std::size_t n = 1; n <= 101; ++n)
    {
        const std::vector<double> diagonal(n, a);
        const std::vector<double> off_diagonal(n - 1, std::sqrt(b));
        const TridiagonalEigen result = ql(diagonal, off_diagonal);
        assert(result.converged);
        const double norm = tridiagonal_norm(diagonal, off_diagonal);
        for (std::size_t i = 0; i < n; ++i)
        {
            // Ascending eigenvalues have descending angles.
            const double angle = static_cast<double>(n - i) * pi / static_cast<double>(n + 1);
            const double eigenvalue = a + (2.0 * std::sqrt(b) * std::cos(angle));
            const double squared_first_component = 2.0 / static_cast<double>(n + 1) * std::sin(angle) * std::sin(angle);
            assert(std::abs(result.eigenvalues[i] - eigenvalue) <= 2.0e-14 * norm);
            assert(std::abs((result.first_components[i] * result.first_components[i]) - squared_first_component) <= 2.0e-14);
        }
    }
}

// On seeded random tridiagonal matrices of size 2 to 40 with entries in
// [-1, 1), the eigenvalues and squared first components agree with those of
// the Jacobi method. The largest differences, measured with Apple clang and
// GCC 12 and 16, each at -O0 and -O2, are 6.0e-15 of the norm for the
// eigenvalues and 6.6e-14 for the squared first components, against
// tolerances of 3e-14 and 2e-13. The smallest eigenvalue gap among these
// matrices is 1.6e-5 of the norm, so the first components are well defined.
void test_ql_agrees_with_the_jacobi_method()
{
    std::mt19937_64 generator(20261212);
    for (int trial = 0; trial < 400; ++trial)
    {
        const auto [diagonal, off_diagonal] = random_tridiagonal(generator);
        const std::size_t n = diagonal.size();
        DenseMatrix matrix(n, n);
        for (std::size_t i = 0; i < n; ++i)
        {
            matrix(i, i) = diagonal[i];
        }
        for (std::size_t i = 0; i + 1 < n; ++i)
        {
            matrix(i, i + 1) = off_diagonal[i];
            matrix(i + 1, i) = off_diagonal[i];
        }
        const TridiagonalEigen result = ql(diagonal, off_diagonal);
        const EigenDecomposition decomposition = eigen(matrix);
        assert(result.converged);
        assert(decomposition.converged);
        const double norm = tridiagonal_norm(diagonal, off_diagonal);
        for (std::size_t i = 0; i < n; ++i)
        {
            assert(std::abs(result.eigenvalues[i] - decomposition.eigenvalues[i]) <= 3.0e-14 * norm);
            const double squared = result.first_components[i] * result.first_components[i];
            const double jacobi_squared = decomposition.eigenvectors(0, i) * decomposition.eigenvectors(0, i);
            assert(std::abs(squared - jacobi_squared) <= 2.0e-13);
        }
    }
}

// The eigenvalues and squared first components form the spectral measure of
// the first unit vector, so sum_i v_i^2 lambda_i^k = (J^k)_00 for every k.
// The right side is computed from the matrix alone, by repeated products with
// the first unit vector, which checks the solver without the Jacobi method.
// With J scaled by its norm, the largest error for k up to min(2n - 1, 30),
// measured with Apple clang and GCC 12 and 16, each at -O0 and -O2, is 2.1e-15,
// against a tolerance of 2e-14.
void test_ql_reproduces_the_spectral_moments()
{
    std::mt19937_64 generator(5);
    for (int trial = 0; trial < 100; ++trial)
    {
        const auto [diagonal, off_diagonal] = random_tridiagonal(generator);
        const std::size_t n = diagonal.size();
        const TridiagonalEigen result = ql(diagonal, off_diagonal);
        assert(result.converged);
        const double norm = tridiagonal_norm(diagonal, off_diagonal);
        std::vector<double> power(n, 0.0);
        power[0] = 1.0;
        for (std::size_t k = 0; k <= std::min<std::size_t>((2 * n) - 1, 30); ++k)
        {
            double moment = 0.0;
            for (std::size_t i = 0; i < n; ++i)
            {
                moment += result.first_components[i] * result.first_components[i] * std::pow(result.eigenvalues[i] / norm, static_cast<double>(k));
            }
            assert(std::abs(moment - power[0]) <= 2.0e-14);
            std::vector<double> next(n, 0.0);
            for (std::size_t i = 0; i < n; ++i)
            {
                next[i] = diagonal[i] * power[i];
                if (i > 0)
                {
                    next[i] += off_diagonal[i - 1] * power[i - 1];
                }
                if (i + 1 < n)
                {
                    next[i] += off_diagonal[i] * power[i + 1];
                }
                next[i] /= norm;
            }
            power = next;
        }
    }
}

// Scaling the matrix by a power of two scales every eigenvalue by exactly that
// power and leaves every first component unchanged, bit for bit.
void test_ql_power_of_two_scaling_gives_exactly_scaled_results()
{
    std::mt19937_64 generator(7);
    std::vector<double> diagonal(25);
    std::vector<double> off_diagonal(24);
    for (double& value : diagonal)
    {
        value = symmetric_uniform(generator);
    }
    for (double& value : off_diagonal)
    {
        value = symmetric_uniform(generator);
    }
    const TridiagonalEigen reference = ql(diagonal, off_diagonal);
    assert(reference.converged);
    for (const int exponent : {-60, -7, 3, 50})
    {
        std::vector<double> scaled_diagonal = diagonal;
        std::vector<double> scaled_off_diagonal = off_diagonal;
        for (double& value : scaled_diagonal)
        {
            value = std::ldexp(value, exponent);
        }
        for (double& value : scaled_off_diagonal)
        {
            value = std::ldexp(value, exponent);
        }
        const TridiagonalEigen scaled = ql(scaled_diagonal, scaled_off_diagonal);
        assert(scaled.converged);
        for (std::size_t i = 0; i < diagonal.size(); ++i)
        {
            assert(scaled.eigenvalues[i] == std::ldexp(reference.eigenvalues[i], exponent));
            assert(scaled.first_components[i] == reference.first_components[i]);
        }
    }
}

// A budget of one step, too small for this matrix, is reported as not
// converged, and the default budget suffices for the same matrix.
void test_ql_exhausted_budget_is_reported()
{
    const std::vector<double> diagonal{1.0, 2.0, 3.0};
    const std::vector<double> off_diagonal{0.5, 0.5};
    assert(!qmomkit::internal::tridiagonal_ql_eigen(diagonal, off_diagonal, {1}).converged);
    assert(ql(diagonal, off_diagonal).converged);
}

// A non-finite entry on the diagonal or the off-diagonal is reported as not
// converged, with no eigenvalues and no first components.
void test_ql_non_finite_input_is_reported()
{
    const TridiagonalEigen nan_diagonal = ql({1.0, std::numeric_limits<double>::quiet_NaN(), 2.0}, {0.5, 0.5});
    const TridiagonalEigen infinite_off_diagonal = ql({1.0, 2.0, 3.0}, {0.5, std::numeric_limits<double>::infinity()});
    for (const TridiagonalEigen& result : {nan_diagonal, infinite_off_diagonal})
    {
        assert(!result.converged);
        assert(result.eigenvalues.empty());
        assert(result.first_components.empty());
    }
}

// The Wilkinson shift makes the iteration converge in few steps. Every random
// matrix of the agreement test converges within 3 n steps for size n. The
// matrices need at most 2.61 n steps and 2.25 n on average, measured with
// Apple clang and GCC 12 and 16, each at -O0 and -O2. A wrong sign of the
// shift correction still converges, but needs up to 4.0 n, so this test
// catches it.
void test_ql_converges_within_three_steps_per_row()
{
    std::mt19937_64 generator(20261212);
    for (int trial = 0; trial < 400; ++trial)
    {
        const auto [diagonal, off_diagonal] = random_tridiagonal(generator);
        assert(qmomkit::internal::tridiagonal_ql_eigen(diagonal, off_diagonal, {3 * diagonal.size()}).converged);
    }
}

} // namespace

int main(const int argc, char** argv)
{
    return qmomkit::test::dispatch_test_case(
        argc, argv,
        {
            {"two_by_two_matrices_match_the_closed_form", test_two_by_two_matrices_match_the_closed_form},
            {"diagonal_matrix_is_returned_sorted_and_exact", test_diagonal_matrix_is_returned_sorted_and_exact},
            {"repeated_eigenvalue_gives_an_orthonormal_basis", test_repeated_eigenvalue_gives_an_orthonormal_basis},
            {"gauss_legendre_nodes_and_weights_match_the_closed_form", test_gauss_legendre_nodes_and_weights_match_the_closed_form},
            {"gauss_legendre_rules_integrate_polynomials_exactly", test_gauss_legendre_rules_integrate_polynomials_exactly},
            {"power_of_two_scaling_gives_exactly_scaled_results", test_power_of_two_scaling_gives_exactly_scaled_results},
            {"small_and_large_matrices_are_diagonalized_accurately", test_small_and_large_matrices_are_diagonalized_accurately},
            {"exhausted_rotation_budget_is_reported", test_exhausted_rotation_budget_is_reported},
            {"ql_matrices_of_size_one_and_two_match_the_closed_form", test_ql_matrices_of_size_one_and_two_match_the_closed_form},
            {"ql_diagonal_and_split_matrices", test_ql_diagonal_and_split_matrices},
            {"ql_constant_coefficient_matrices_match_the_closed_form", test_ql_constant_coefficient_matrices_match_the_closed_form},
            {"ql_agrees_with_the_jacobi_method", test_ql_agrees_with_the_jacobi_method},
            {"ql_reproduces_the_spectral_moments", test_ql_reproduces_the_spectral_moments},
            {"ql_power_of_two_scaling_gives_exactly_scaled_results", test_ql_power_of_two_scaling_gives_exactly_scaled_results},
            {"ql_exhausted_budget_is_reported", test_ql_exhausted_budget_is_reported},
            {"ql_non_finite_input_is_reported", test_ql_non_finite_input_is_reported},
            {"ql_converges_within_three_steps_per_row", test_ql_converges_within_three_steps_per_row},
        });
}

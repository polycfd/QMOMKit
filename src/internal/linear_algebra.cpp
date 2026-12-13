#include "linear_algebra.hpp"

#include "numeric_utils.hpp"
#include "performance.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <utility>

namespace qmomkit::internal
{
namespace
{

[[nodiscard]] bool matrix_all_finite(const DenseMatrix& matrix)
{
    for (std::size_t row = 0; row < matrix.rows(); ++row)
    {
        for (std::size_t col = 0; col < matrix.cols(); ++col)
        {
            if (!std::isfinite(matrix(row, col)))
            {
                return false;
            }
        }
    }
    return true;
}

} // namespace

double matrix_infinity_norm(const DenseMatrix& matrix)
{
    double norm = 0.0;
    for (std::size_t row = 0; row < matrix.rows(); ++row)
    {
        double row_sum = 0.0;
        for (std::size_t col = 0; col < matrix.cols(); ++col)
        {
            row_sum += std::abs(matrix(row, col));
        }
        norm = std::max(norm, row_sum);
    }
    return norm;
}

LinearSolveResult solve_dense(DenseMatrix matrix, DenseMatrix rhs, const double singular_tolerance, const std::string& singular_message)
{
    performance::record_dense_linear_solve();
    const std::size_t n = matrix.rows();
    const std::size_t rhs_cols = rhs.cols();
    // Pivots are compared with the matrix itself, so scaling the whole matrix,
    // for example by the number density it carries, does not change the result.
    const double scale = matrix_infinity_norm(matrix);

    for (std::size_t pivot_col = 0; pivot_col < n; ++pivot_col)
    {
        std::size_t pivot_row = pivot_col;
        double max_abs = std::abs(matrix(pivot_col, pivot_col));
        for (std::size_t row = pivot_col + 1; row < n; ++row)
        {
            const double candidate = std::abs(matrix(row, pivot_col));
            if (candidate > max_abs)
            {
                max_abs = candidate;
                pivot_row = row;
            }
        }

        if (max_abs <= singular_tolerance * scale)
        {
            return LinearSolveResult{DenseMatrix(n, rhs_cols), false, singular_message};
        }

        if (pivot_row != pivot_col)
        {
            for (std::size_t col = 0; col < n; ++col)
            {
                std::swap(matrix(pivot_col, col), matrix(pivot_row, col));
            }
            for (std::size_t col = 0; col < rhs_cols; ++col)
            {
                std::swap(rhs(pivot_col, col), rhs(pivot_row, col));
            }
        }

        for (std::size_t row = pivot_col + 1; row < n; ++row)
        {
            const double factor = matrix(row, pivot_col) / matrix(pivot_col, pivot_col);
            matrix(row, pivot_col) = 0.0;
            for (std::size_t col = pivot_col + 1; col < n; ++col)
            {
                matrix(row, col) -= factor * matrix(pivot_col, col);
            }
            for (std::size_t col = 0; col < rhs_cols; ++col)
            {
                rhs(row, col) -= factor * rhs(pivot_col, col);
            }
        }
    }

    DenseMatrix solution(n, rhs_cols);
    for (std::size_t reverse_row = n; reverse_row > 0; --reverse_row)
    {
        const std::size_t row = reverse_row - 1;
        for (std::size_t rhs_col = 0; rhs_col < rhs_cols; ++rhs_col)
        {
            double value = rhs(row, rhs_col);
            for (std::size_t col = row + 1; col < n; ++col)
            {
                value -= matrix(row, col) * solution(col, rhs_col);
            }
            solution(row, rhs_col) = value / matrix(row, row);
        }
    }

    if (!matrix_all_finite(solution))
    {
        return LinearSolveResult{DenseMatrix(n, rhs_cols), false, "Dense linear solve produced non-finite solution values."};
    }

    return LinearSolveResult{std::move(solution), true, ""};
}

DenseMatrix make_identity(const std::size_t n)
{
    DenseMatrix identity(n, n);
    for (std::size_t i = 0; i < n; ++i)
    {
        identity(i, i) = 1.0;
    }
    return identity;
}

double residual_norm(const DenseMatrix& matrix, const DenseMatrix& solution, const DenseMatrix& rhs)
{
    performance::record_residual_check();
    double sum = 0.0;
    for (std::size_t row = 0; row < matrix.rows(); ++row)
    {
        for (std::size_t col = 0; col < rhs.cols(); ++col)
        {
            double reconstructed = 0.0;
            for (std::size_t k = 0; k < matrix.cols(); ++k)
            {
                reconstructed += matrix(row, k) * solution(k, col);
            }
            const double difference = reconstructed - rhs(row, col);
            sum += difference * difference;
        }
    }
    return std::sqrt(sum);
}

double condition_estimate(const DenseMatrix& matrix, const double singular_tolerance)
{
    performance::record_condition_estimate();
    LinearSolveResult inverse = solve_dense(matrix, make_identity(matrix.rows()), singular_tolerance, "");
    if (!inverse.success)
    {
        return std::numeric_limits<double>::infinity();
    }
    return matrix_infinity_norm(matrix) * matrix_infinity_norm(inverse.solution);
}

namespace
{

// The exponent shift that places the largest entry in [1, 2); zero for a zero
// matrix or one with a non-finite entry, which is then left unscaled.
[[nodiscard]] int power_of_two_shift(const DenseMatrix& matrix)
{
    double largest = 0.0;
    for (std::size_t row = 0; row < matrix.rows(); ++row)
    {
        for (std::size_t col = 0; col < matrix.cols(); ++col)
        {
            const double value = std::abs(matrix(row, col));
            if (!std::isfinite(value))
            {
                return 0;
            }
            largest = std::max(largest, value);
        }
    }
    if (largest == 0.0)
    {
        return 0;
    }
    int exponent = 0;
    static_cast<void>(std::frexp(largest, &exponent));
    return 1 - exponent;
}

void rotate(DenseMatrix& matrix, DenseMatrix& eigenvectors, const std::size_t p, const std::size_t q)
{
    if (matrix(p, q) == 0.0)
    {
        return;
    }

    const double tau = (matrix(q, q) - matrix(p, p)) / (2.0 * matrix(p, q));
    const double sign = tau >= 0.0 ? 1.0 : -1.0;
    const double t = sign / (std::abs(tau) + std::sqrt(1.0 + tau * tau));
    const double c = 1.0 / std::sqrt(1.0 + t * t);
    const double s = t * c;
    const double app = matrix(p, p);
    const double aqq = matrix(q, q);
    const double apq = matrix(p, q);

    matrix(p, p) = app - t * apq;
    matrix(q, q) = aqq + t * apq;
    matrix(p, q) = 0.0;
    matrix(q, p) = 0.0;

    for (std::size_t k = 0; k < matrix.rows(); ++k)
    {
        if (k != p && k != q)
        {
            const double akp = matrix(k, p);
            const double akq = matrix(k, q);
            matrix(k, p) = c * akp - s * akq;
            matrix(p, k) = matrix(k, p);
            matrix(k, q) = s * akp + c * akq;
            matrix(q, k) = matrix(k, q);
        }
    }

    for (std::size_t k = 0; k < eigenvectors.rows(); ++k)
    {
        const double vkp = eigenvectors(k, p);
        const double vkq = eigenvectors(k, q);
        eigenvectors(k, p) = c * vkp - s * vkq;
        eigenvectors(k, q) = s * vkp + c * vkq;
    }
}

} // namespace

EigenDecomposition symmetric_jacobi_eigen(DenseMatrix matrix, const JacobiOptions& options)
{
    const std::size_t n = matrix.rows();
    DenseMatrix eigenvectors(n, n);
    for (std::size_t i = 0; i < n; ++i)
    {
        eigenvectors(i, i) = 1.0;
    }

    // Scaling by a power of two is exact, except for entries so far below the
    // largest that they leave the normal range, which lie far below the
    // tolerance. Every rotation parameter is a ratio of entries, so the
    // rotations are those of the unscaled matrix while the tolerance becomes
    // relative to its largest entry.
    const int shift = power_of_two_shift(matrix);
    for (std::size_t row = 0; row < n; ++row)
    {
        for (std::size_t col = 0; col < n; ++col)
        {
            matrix(row, col) = std::ldexp(matrix(row, col), shift);
        }
    }

    const std::size_t max_rotations = options.max_rotations > 0 ? options.max_rotations : 10 * n * n;
    bool converged = false;
    for (std::size_t rotation = 0;; ++rotation)
    {
        // Convergence is tested by the largest off-diagonal magnitude found
        // below. A separate off-diagonal norm check would be redundant: the
        // norm bounds that maximum from above, so it can only stop the
        // iteration where the maximum already does.
        std::size_t p = 0;
        std::size_t q = 0;
        double max_value = 0.0;
        for (std::size_t row = 0; row < n; ++row)
        {
            for (std::size_t col = row + 1; col < n; ++col)
            {
                const double value = std::abs(matrix(row, col));
                if (value > max_value)
                {
                    max_value = value;
                    p = row;
                    q = col;
                }
            }
        }

        if (max_value <= options.tolerance)
        {
            converged = true;
            break;
        }
        if (rotation == max_rotations)
        {
            break;
        }
        rotate(matrix, eigenvectors, p, q);
    }

    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&matrix](const std::size_t lhs, const std::size_t rhs) { return matrix(lhs, lhs) < matrix(rhs, rhs); });

    EigenDecomposition result{std::vector<double>(n, 0.0), DenseMatrix(n, n)};
    for (std::size_t sorted_col = 0; sorted_col < n; ++sorted_col)
    {
        const std::size_t original_col = order[sorted_col];
        result.eigenvalues[sorted_col] = std::ldexp(matrix(original_col, original_col), -shift);
        for (std::size_t row = 0; row < n; ++row)
        {
            result.eigenvectors(row, sorted_col) = eigenvectors(row, original_col);
        }
    }

    result.converged = converged;
    return result;
}

namespace
{

// The exponent shift that places the largest entry of a tridiagonal matrix in
// [1, 2), or zero for a zero matrix. The entries are finite.
[[nodiscard]] int tridiagonal_power_of_two_shift(const std::vector<double>& diagonal, const std::vector<double>& off_diagonal)
{
    double largest = 0.0;
    for (const double value : diagonal)
    {
        largest = std::max(largest, std::abs(value));
    }
    for (const double value : off_diagonal)
    {
        largest = std::max(largest, std::abs(value));
    }
    if (largest == 0.0)
    {
        return 0;
    }
    int exponent = 0;
    static_cast<void>(std::frexp(largest, &exponent));
    return 1 - exponent;
}

// An off-diagonal entry is negligible when its magnitude is at most eps times
// the sum of the magnitudes of its two diagonal neighbors. The test is
// relative, so a power-of-two scaling of the matrix does not change it.
[[nodiscard]] bool negligible_off_diagonal(const double off_diagonal, const double left, const double right)
{
    return std::abs(off_diagonal) <= std::numeric_limits<double>::epsilon() * (std::abs(left) + std::abs(right));
}

struct PlaneRotation
{
    double c = 1.0;
    double s = 0.0;
    double r = 0.0;
};

// The rotation [c s; -s c] that maps the vector (x, z) to (r, 0). It is formed
// from the ratio of the smaller to the larger magnitude, so no square can
// overflow, an underflow of the squared ratio is harmless, and c and s stay the
// same when x and z are scaled by the same power of two.
[[nodiscard]] PlaneRotation plane_rotation(const double x, const double z)
{
    if (z == 0.0)
    {
        return {1.0, 0.0, x};
    }
    if (std::abs(x) >= std::abs(z))
    {
        const double ratio = z / x;
        const double length = std::sqrt(1.0 + (ratio * ratio));
        const double c = 1.0 / length;
        return {c, ratio * c, x * length};
    }
    const double ratio = x / z;
    const double length = std::sqrt(1.0 + (ratio * ratio));
    const double s = 1.0 / length;
    return {ratio * s, s, z * length};
}

// The Wilkinson shift, the eigenvalue of the trailing 2 x 2 block [a b; b c]
// that is closer to c (Golub & Van Loan, 2013, section 8.3), written with the
// ratio g = (a - c) / (2 b). The block is unreduced, so b is not negligible,
// |g| stays below 1 / (2 eps), and g^2 + 1 cannot overflow.
[[nodiscard]] double wilkinson_shift(const double a, const double b, const double c)
{
    const double g = (a - c) / (2.0 * b);
    const double root = std::sqrt((g * g) + 1.0);
    return c - (b / (g >= 0.0 ? g + root : g - root));
}

// One implicit QR step with the Wilkinson shift on the unreduced block
// [first, last] of the tridiagonal matrix with diagonal d and off-diagonal e
// (Golub & Van Loan, 2013, section 8.3). The first rotation is that of the
// first column of the shifted block, and each further rotation removes the
// entry that the previous one created below the off-diagonal, so the block
// stays tridiagonal. Every rotation is also applied to `last_row`, the last
// row of the accumulated eigenvector matrix.
void implicit_qr_step(std::vector<double>& d, std::vector<double>& e, std::vector<double>& last_row, const std::size_t first, const std::size_t last)
{
    const double shift = wilkinson_shift(d[last - 1], e[last - 1], d[last]);
    double x = d[first] - shift;
    double z = e[first];
    for (std::size_t k = first; k < last; ++k)
    {
        const PlaneRotation rotation = plane_rotation(x, z);
        const double c = rotation.c;
        const double s = rotation.s;
        if (k > first)
        {
            e[k - 1] = rotation.r;
        }
        const double alpha = d[k];
        const double beta = e[k];
        const double gamma = d[k + 1];
        d[k] = (c * c * alpha) + (2.0 * c * s * beta) + (s * s * gamma);
        d[k + 1] = (s * s * alpha) - (2.0 * c * s * beta) + (c * c * gamma);
        e[k] = (c * s * (gamma - alpha)) + (((c * c) - (s * s)) * beta);
        if (k + 1 < last)
        {
            x = e[k];
            z = s * e[k + 1];
            e[k + 1] *= c;
        }
        const double left = last_row[k];
        const double right = last_row[k + 1];
        last_row[k] = (c * left) + (s * right);
        last_row[k + 1] = (c * right) - (s * left);
    }
}

} // namespace

TridiagonalEigen tridiagonal_ql_eigen(const std::vector<double>& diagonal, const std::vector<double>& off_diagonal, const QlOptions& options)
{
    const std::size_t n = diagonal.size();
    assert(n == 0 || off_diagonal.size() + 1 == n);
    TridiagonalEigen result;
    if (n == 0)
    {
        return result;
    }
    if (!all_finite(diagonal) || !all_finite(off_diagonal))
    {
        result.converged = false;
        return result;
    }

    // The QL iteration on the matrix is the QR iteration on the matrix in
    // reverse order. It deflates from the top of the matrix, where matrices
    // that grow down the diagonal, as the continued Jacobi matrices of the
    // gamma and lognormal continuations of GQMOM do, hold their smallest
    // entries, so their smallest eigenvalues keep their relative accuracy.
    // Their first rotation subtracts the shift from their largest entry, which
    // can round the shift away and slow the convergence, but not the accuracy.
    const int scale = tridiagonal_power_of_two_shift(diagonal, off_diagonal);
    std::vector<double> d(n);
    std::vector<double> e(n - 1);
    for (std::size_t i = 0; i < n; ++i)
    {
        d[i] = std::ldexp(diagonal[n - 1 - i], scale);
    }
    for (std::size_t i = 0; i + 1 < n; ++i)
    {
        e[i] = std::ldexp(off_diagonal[n - 2 - i], scale);
    }
    // The first row of the eigenvector matrix of the matrix is the last row of
    // that of the reversed matrix, which starts as the identity.
    std::vector<double> last_row(n, 0.0);
    last_row[n - 1] = 1.0;

    const std::size_t budget = options.max_iterations > 0 ? options.max_iterations : 30 * n;
    bool converged = true;
    std::size_t last = n - 1;
    std::size_t iterations = 0;
    while (last > 0)
    {
        if (negligible_off_diagonal(e[last - 1], d[last - 1], d[last]))
        {
            e[last - 1] = 0.0;
            --last;
            continue;
        }
        std::size_t first = last - 1;
        while (first > 0 && !negligible_off_diagonal(e[first - 1], d[first - 1], d[first]))
        {
            --first;
        }
        if (first > 0)
        {
            e[first - 1] = 0.0;
        }
        if (iterations == budget)
        {
            converged = false;
            break;
        }
        ++iterations;
        implicit_qr_step(d, e, last_row, first, last);
    }

    // The eigenvalues are sorted in ascending order, and equal ones keep a
    // fixed order.
    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&d](const std::size_t lhs, const std::size_t rhs) { return d[lhs] < d[rhs]; });
    result.eigenvalues.resize(n);
    result.first_components.resize(n);
    for (std::size_t i = 0; i < n; ++i)
    {
        result.eigenvalues[i] = std::ldexp(d[order[i]], -scale);
        result.first_components[i] = last_row[order[i]];
    }
    result.converged = converged;
    return result;
}

} // namespace qmomkit::internal

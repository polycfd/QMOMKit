#include "qmomkit/qmomkit.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <exception>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace
{

// Configured maximum node count, as for the velocity in the adaptive
// branch-specific quadrature study.
constexpr std::size_t maximum_nodes = 5;
// Weight and separation thresholds of both procedures: the QMOMKit defaults,
// so that the procedures differ only in how they detect that the moments
// support fewer nodes, and in the separation measure for two nodes.
constexpr double weight_threshold = 1.0e-10;
constexpr double separation_threshold = 1.0e-10;
// Location of the k-point distributions relative to the spacing of their
// points, which sets the cancellation in the Wheeler recurrence.
constexpr double shifts[] = {0.0, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0};
// Powers of ten of the unit of the coordinate and of the number density.
constexpr int smallest_exponent = -20;
constexpr int largest_exponent = 20;
constexpr int exponent_step = 1;

// Copy of the Jacobi eigensolver QMOMKit uses for its Gauss rules,
// qmomkit::internal::symmetric_jacobi_eigen with power_of_two_shift and rotate
// (src/internal/linear_algebra.cpp), which is not part of the public
// interface. The code is unchanged, except that QMOMKit's internal DenseMatrix
// is replaced by a minimal Matrix with the same interface.
namespace copied
{

class Matrix
{
public:
    Matrix(const std::size_t rows, const std::size_t cols) : rows_(rows), cols_(cols), values_(rows * cols, 0.0) {}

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
        return values_[row * cols_ + col];
    }
    double operator()(const std::size_t row, const std::size_t col) const
    {
        return values_[row * cols_ + col];
    }

private:
    std::size_t rows_;
    std::size_t cols_;
    std::vector<double> values_;
};

struct EigenDecomposition
{
    std::vector<double> eigenvalues;
    Matrix eigenvectors;
    bool converged = true;
};

struct JacobiOptions
{
    double tolerance = std::numeric_limits<double>::epsilon();
    std::size_t max_rotations = 0;
};

[[nodiscard]] int power_of_two_shift(const Matrix& matrix)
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

void rotate(Matrix& matrix, Matrix& eigenvectors, const std::size_t p, const std::size_t q)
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

EigenDecomposition symmetric_jacobi_eigen(Matrix matrix, const JacobiOptions& options)
{
    const std::size_t n = matrix.rows();
    Matrix eigenvectors(n, n);
    for (std::size_t i = 0; i < n; ++i)
    {
        eigenvectors(i, i) = 1.0;
    }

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

    EigenDecomposition result{std::vector<double>(n, 0.0), Matrix(n, n)};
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

} // namespace copied

// The adaptive Wheeler algorithm of Yuan and Fox (2011, Appendix A), applied
// to the recurrence that QMOMKit computes. The node count is the smallest k
// with sigma(k, k) <= 0, or the maximum if there is none. It is then reduced
// until the Gauss rule satisfies min(w)/max(w) > rmin and mindab/maxmab > eabs,
// where mindab and maxmab are the smallest and largest distances between
// abscissas, and maxmab = 1 for two nodes.
std::size_t yuan_fox_node_count(const qmomkit::MomentSet& moments)
{
    const qmomkit::WheelerRecurrence recurrence = qmomkit::compute_wheeler_recurrence(moments, maximum_nodes);
    if (!recurrence.ok())
    {
        throw std::runtime_error("Wheeler recurrence failed: " + recurrence.message);
    }

    std::size_t n = maximum_nodes;
    for (std::size_t k = 1; k < maximum_nodes; ++k)
    {
        if (recurrence.sigma[k] <= 0.0)
        {
            n = k;
            break;
        }
    }

    for (; n > 1; --n)
    {
        copied::Matrix jacobi(n, n);
        for (std::size_t i = 0; i < n; ++i)
        {
            jacobi(i, i) = recurrence.a[i];
        }
        for (std::size_t i = 1; i < n; ++i)
        {
            jacobi(i - 1, i) = std::sqrt(recurrence.b[i]);
            jacobi(i, i - 1) = jacobi(i - 1, i);
        }
        const copied::EigenDecomposition eigen = copied::symmetric_jacobi_eigen(jacobi, {});
        if (!eigen.converged)
        {
            throw std::runtime_error("Jacobi eigensolver did not converge.");
        }

        double smallest_weight = std::numeric_limits<double>::infinity();
        double largest_weight = 0.0;
        for (std::size_t i = 0; i < n; ++i)
        {
            const double weight = moments[0] * eigen.eigenvectors(0, i) * eigen.eigenvectors(0, i);
            smallest_weight = std::min(smallest_weight, weight);
            largest_weight = std::max(largest_weight, weight);
        }
        // The eigenvalues are sorted, so the smallest distance is between
        // neighbours and the largest between the outermost abscissas.
        double smallest_distance = std::numeric_limits<double>::infinity();
        for (std::size_t i = 1; i < n; ++i)
        {
            smallest_distance = std::min(smallest_distance, eigen.eigenvalues[i] - eigen.eigenvalues[i - 1]);
        }
        const double largest_distance = n == 2 ? 1.0 : eigen.eigenvalues[n - 1] - eigen.eigenvalues[0];

        if (smallest_weight / largest_weight > weight_threshold && smallest_distance / largest_distance > separation_threshold)
        {
            break;
        }
    }
    return n;
}

std::size_t qmomkit_node_count(const qmomkit::MomentSet& moments)
{
    qmomkit::WheelerOptions options;
    options.rmin = weight_threshold;
    options.eabs = separation_threshold;
    const qmomkit::Quadrature1D quadrature = qmomkit::compute_quadrature(moments, maximum_nodes, options);
    if (!quadrature.ok())
    {
        throw std::runtime_error("QMOMKit reconstruction failed: " + quadrature.message);
    }
    return quadrature.abscissas.size();
}

// Moments of orders 0 to 2 * maximum_nodes - 1 of k equally weighted points
// at unit * (shift + j - (k - 1) / 2), j = 0, ..., k - 1, with total number
// density number_density, computed in long double and rounded to double.
qmomkit::MomentSet k_point_moments(const std::size_t k, const double shift, const long double unit, const long double number_density)
{
    std::vector<double> moments(2 * maximum_nodes, 0.0);
    for (std::size_t order = 0; order < moments.size(); ++order)
    {
        long double moment = 0.0L;
        for (std::size_t j = 0; j < k; ++j)
        {
            const long double point = unit * (static_cast<long double>(shift) + static_cast<long double>(j) - 0.5L * static_cast<long double>(k - 1));
            long double power = number_density / static_cast<long double>(k);
            for (std::size_t factor = 0; factor < order; ++factor)
            {
                power *= point;
            }
            moment += power;
        }
        moments[order] = static_cast<double>(moment);
    }
    return qmomkit::MomentSet(moments);
}

} // namespace

int main()
{
    try
    {
        std::ofstream output("degeneracy_detection.csv");
        if (!output)
        {
            throw std::runtime_error("Could not open degeneracy_detection.csv for writing.");
        }
        // One row per number of points: the number of moment sets and how many
        // of them each procedure reconstructs with fewer or more nodes than
        // points, and the largest unit exponent among the sets for which the
        // procedure of Yuan and Fox returns fewer nodes (empty if none).
        output << "points,moment_sets,qmomkit_fewer,qmomkit_more,yuan_fox_fewer,yuan_fox_more,yuan_fox_fewer_largest_unit_exponent\n";
        bool qmomkit_correct = true;
        for (std::size_t k = 1; k < maximum_nodes; ++k)
        {
            std::size_t sets = 0;
            std::size_t qmomkit_fewer = 0;
            std::size_t qmomkit_more = 0;
            std::size_t yuan_fox_fewer = 0;
            std::size_t yuan_fox_more = 0;
            int yuan_fox_fewer_largest_unit_exponent = std::numeric_limits<int>::min();
            for (const double shift : shifts)
            {
                for (int unit_exponent = smallest_exponent; unit_exponent <= largest_exponent; unit_exponent += exponent_step)
                {
                    for (int density_exponent = smallest_exponent; density_exponent <= largest_exponent; density_exponent += exponent_step)
                    {
                        const qmomkit::MomentSet moments =
                            k_point_moments(k, shift, std::pow(10.0L, unit_exponent), std::pow(10.0L, density_exponent));
                        const std::size_t qmomkit_nodes = qmomkit_node_count(moments);
                        const std::size_t yuan_fox_nodes = yuan_fox_node_count(moments);
                        ++sets;
                        qmomkit_fewer += qmomkit_nodes < k ? 1 : 0;
                        qmomkit_more += qmomkit_nodes > k ? 1 : 0;
                        yuan_fox_more += yuan_fox_nodes > k ? 1 : 0;
                        if (yuan_fox_nodes < k)
                        {
                            ++yuan_fox_fewer;
                            yuan_fox_fewer_largest_unit_exponent = std::max(yuan_fox_fewer_largest_unit_exponent, unit_exponent);
                        }
                    }
                }
            }
            output << k << ',' << sets << ',' << qmomkit_fewer << ',' << qmomkit_more << ',' << yuan_fox_fewer << ',' << yuan_fox_more << ',';
            if (yuan_fox_fewer > 0)
            {
                output << yuan_fox_fewer_largest_unit_exponent;
            }
            output << '\n';
            qmomkit_correct = qmomkit_correct && qmomkit_fewer == 0 && qmomkit_more == 0;
        }

        // QMOMKit must return k nodes for every moment set; the procedure of
        // Yuan and Fox is only compared.
        if (!qmomkit_correct)
        {
            std::cerr << "QMOMKit returned a node count different from the number of points.\n";
            return 1;
        }
        return 0;
    }
    catch (const std::exception& error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
}

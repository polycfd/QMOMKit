// Public configuration loaders rejecting malformed or incomplete .qmom files.
//
// What is verified
//   That each faulty configuration is refused with a specific error, and that
//   the loader returns no case at all rather than a partially constructed one
//   a caller might then use.
//
// How the reference is constructed
//   By construction rather than by computation: each case is a .qmom file
//   containing one deliberate fault - a malformed section header, an invalid
//   boolean, missing moments, a hierarchy the loader cannot infer, an unknown
//   Vandermonde solver, a moment set that cannot support the requested node
//   count, for the classical and the hyperbolic family, an unknown QMOM
//   family, abscissa bounds with the hyperbolic family, a repeated dimension
//   in the conditioning order, an incomplete moment tensor, and for CQMOM an
//   unknown family name, abscissa bounds on a
//   hyperbolic coordinate and a tensor without the moment of order 2n of a
//   hyperbolic coordinate. The expected error is written beside each case. There is no numerical reference
//   because no case should be produced.
//
// Pass criteria
//   The load must fail, the reported error must identify the intended cause
//   and name the file, followed by the line of the fault where it sits on one
//   line, and the result must hold no case. Checking failure alone would not
//   distinguish a correct diagnosis from an unrelated one.
//
// Reproduce
//   ctest -R verification_configuration
//
// Build modes
//   Both. Checks go through QMOMKIT_VERIFY_*, not assert().

#include "../verification_helpers.hpp"
#include "qmomkit/configuration.hpp"

#include <cstddef>
#include <filesystem>
#include <iostream>
#include <optional>
#include <string>
#include <vector>

namespace
{

enum class Loader
{
    qmom,
    cqmom
};

struct ExpectedFailure
{
    std::string filename;
    Loader loader = Loader::qmom;
    std::string message_fragment;
    // The line of the fault, for faults that sit on one line.
    std::optional<std::size_t> line;
};

template <class T> bool has_message_fragment(const qmomkit::config::ConfigurationResult<T>& result, const std::string& fragment)
{
    return result.error().find(fragment) != std::string::npos;
}

template <class T> bool has_source_name(const qmomkit::config::ConfigurationResult<T>& result, const std::filesystem::path& path)
{
    return result.error().find(path.string()) != std::string::npos;
}

template <class T> bool reports_line(const qmomkit::config::ConfigurationResult<T>& result, const std::filesystem::path& path, const std::size_t line)
{
    // A located error reads "<file>:<line>: <message>". The colon after the
    // number keeps line 1 from matching line 15.
    return result.error().find(path.string() + ':' + std::to_string(line) + ':') != std::string::npos;
}

template <class T>
void verify_failed_load(const qmomkit::config::ConfigurationResult<T>& result, const ExpectedFailure& expected, const std::filesystem::path& path)
{
    // Public loaders must not hand a user a partially constructed case when
    // configuration validation fails. The result reports the failure through
    // ok() and operator bool, and value() throws std::bad_optional_access, as
    // the user reference documents. The diagnostic string is the supported way
    // for applications to explain the bad file to the user.
    QMOMKIT_VERIFY_CHECK(!result.ok());
    QMOMKIT_VERIFY_CHECK(!result);
    bool value_refused = false;
    try
    {
        static_cast<void>(result.value());
    }
    catch (const std::bad_optional_access&)
    {
        value_refused = true;
    }
    QMOMKIT_VERIFY_CHECK(value_refused);
    QMOMKIT_VERIFY_CHECK(!result.error().empty());
    if (!has_message_fragment(result, expected.message_fragment))
    {
        std::cerr << "Expected message fragment: " << expected.message_fragment << '\n';
        std::cerr << "  returned: " << result.error() << '\n';
    }
    QMOMKIT_VERIFY_CHECK(has_message_fragment(result, expected.message_fragment));
    QMOMKIT_VERIFY_CHECK(has_source_name(result, path));
    if (expected.line.has_value())
    {
        if (!reports_line(result, path, *expected.line))
        {
            std::cerr << "Expected line " << *expected.line << " in: " << result.error() << '\n';
        }
        QMOMKIT_VERIFY_CHECK(reports_line(result, path, *expected.line));
    }
}

void verify_case(const ExpectedFailure& expected, const std::filesystem::path& directory)
{
    const std::filesystem::path path = directory / expected.filename;
    QMOMKIT_VERIFY_CHECK(std::filesystem::exists(path));

    if (expected.loader == Loader::qmom)
    {
        verify_failed_load(qmomkit::config::load_qmom(path), expected, path);
    }
    else
    {
        verify_failed_load(qmomkit::config::load_cqmom_prepared(path), expected, path);
    }
}

} // namespace

int main(const int argc, char** argv)
{
    if (argc < 2 || argc > 2)
    {
        std::cerr << "Usage: configuration_failures_verification <failure-case.qmom>\n";
        return 2;
    }

    const std::filesystem::path case_directory = std::filesystem::path(argv[1]).parent_path();

    const std::vector<ExpectedFailure> failures{
        // A malformed section header is the representative syntax error. Users
        // should see a syntax failure tied to the offending file and line.
        {"malformed_syntax.qmom", Loader::qmom, "Malformed section header.", 1},

        // Invalid booleans are common copy/edit mistakes. They must be rejected
        // instead of interpreted with truthy/falsy conventions.
        {"qmom_invalid_adaptive.qmom", Loader::qmom, "qmom.adaptive must be true or false.", 5},

        // A QMOM case needs either explicit moments or an analytical
        // initialization. Without one, no meaningful case can be created.
        {"qmom_missing_moments.qmom", Loader::qmom, "QMOM configuration requires either '[moments] values'"},

        // Syntax is valid here, but the requested two-node inversion does not
        // have the required four raw moments. This should fail at case creation
        // time, before compute_qmom(...) is called.
        {"qmom_insufficient_moments.qmom", Loader::qmom, "requires at least 2 * node_count moments."},

        // The QMOM family is classical, hyperbolic or generalized; another
        // name must not fall back to the classical family.
        {"qmom_invalid_family.qmom", Loader::qmom, "phase_space.qmom_family must be classical, hyperbolic or generalized.", 3},

        // The hyperbolic family with n = 2 reads five moments, so four are too
        // few even though they would serve the classical family.
        {"qmom_hyperbolic_insufficient_moments.qmom", Loader::qmom, "requires at least 2 * node_count + 1 moments for the hyperbolic family."},

        // HyQMOM is defined on the real line, so a hyperbolic case takes no
        // abscissa bounds, reported at the line of support_lower.
        {"qmom_hyperbolic_abscissa_bounds.qmom", Loader::qmom, "The hyperbolic QMOM family takes no abscissa bounds.", 4},

        // The chyqmom family declares CQMOM coordinates that CHyQMOM
        // reconstructs together, so a QMOM file refuses it at the line of
        // qmom_family.
        {"qmom_chyqmom_family.qmom", Loader::qmom,
         "The chyqmom family declares CQMOM coordinates that CHyQMOM reconstructs together and is not a QMOM family.", 3},

        // Vandermonde solver selection is a user-facing CQMOM option. Unknown
        // names should not silently fall back to the default policy.
        {"cqmom_invalid_vandermonde_solver.qmom", Loader::cqmom, "vandermonde.solver must be", 9},

        // The public CQMOM loader cannot infer a phase-space hierarchy. Missing
        // node counts should be reported as missing required configuration.
        {"cqmom_missing_phase_space.qmom", Loader::cqmom, "Missing required key 'phase_space.node_counts'."},

        // A conditioning order must be a permutation of dimensions. Duplicate
        // dimensions describe an invalid mathematical CQMOM hierarchy.
        {"cqmom_invalid_conditioning_order.qmom", Loader::cqmom, "conditioning_order must be a permutation", 3},

        // The full tensor of raw moments must be complete. Missing tensor
        // entries are rejected before the CQMOM case is exposed to the caller.
        {"cqmom_incomplete_tensor.qmom", Loader::cqmom, "The full tensor of raw moments is incomplete; it is missing 1 of its 4 entries."},

        // A CQMOM coordinate is classical, hyperbolic, generalized or chyqmom.
        // An unknown family name must not fall back to the classical family.
        {"cqmom_invalid_family.qmom", Loader::cqmom, "phase_space.qmom_family must contain classical, hyperbolic, generalized or chyqmom entries.",
         3},

        // HyQMOM is defined on the real line, so a hyperbolic coordinate takes
        // no abscissa bounds, reported at the line of support_lower as in a
        // QMOM file.
        {"cqmom_hyperbolic_abscissa_bounds.qmom", Loader::cqmom, "The hyperbolic QMOM family takes no abscissa bounds.", 4},

        // A hyperbolic coordinate with node count 2 reads its moment of order
        // 4, which a tensor with extent 4 on that axis does not hold.
        {"cqmom_hyperbolic_insufficient_moments.qmom", Loader::cqmom, "The full tensor of raw moments does not contain a required CQMOM moment."},

        // A CQMOM hierarchy has two or three chyqmom coordinates or none,
        // reported at the line of qmom_family when a file declares one.
        {"cqmom_chyqmom_one_coordinate.qmom", Loader::cqmom, "A CQMOM hierarchy must have two or three chyqmom coordinates or none.", 3},

        // The chyqmom coordinates are the last coordinates in conditioning
        // order, reported at the line of qmom_family when a file puts them
        // before a classical coordinate.
        {"cqmom_chyqmom_not_last.qmom", Loader::cqmom, "The chyqmom coordinates must be the last coordinates in conditioning order.", 3},

        // The coordinates before the chyqmom coordinates are classical,
        // reported at the line of qmom_family when a file declares a
        // hyperbolic one.
        {"cqmom_chyqmom_hyperbolic_parent.qmom", Loader::cqmom, "The coordinates before the chyqmom coordinates must be classical.", 3},

        // CHyQMOM is defined on the real line, so a chyqmom coordinate takes
        // no abscissa bounds, reported at the line of support_lower.
        {"cqmom_chyqmom_abscissa_bounds.qmom", Loader::cqmom, "The chyqmom family takes no abscissa bounds.", 4},

        // A branch of a chyqmom coordinate holds one to three nodes, so the
        // chyqmom family requires adaptive node counts, reported at the line of
        // adaptive.
        {"cqmom_chyqmom_fixed.qmom", Loader::cqmom, "The chyqmom family requires adaptive node counts.", 6},
    };

    bool matched = false;
    const std::string selected_filename = std::filesystem::path(argv[1]).filename().string();
    for (const ExpectedFailure& failure : failures)
    {
        if (failure.filename != selected_filename)
        {
            continue;
        }
        matched = true;
        verify_case(failure, case_directory);
    }
    if (!matched)
    {
        std::cerr << "Unknown configuration failure case '" << selected_filename << "'.\n";
        return 2;
    }

    return 0;
}

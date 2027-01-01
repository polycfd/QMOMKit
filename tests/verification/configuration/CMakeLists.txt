qmomkit_add_test_executable(configuration_failures_verification configuration_failures.cpp)

set(configuration_failure_cases
    malformed_syntax.qmom
    qmom_invalid_adaptive.qmom
    qmom_missing_moments.qmom
    qmom_insufficient_moments.qmom
    qmom_invalid_family.qmom
    qmom_hyperbolic_insufficient_moments.qmom
    qmom_hyperbolic_abscissa_bounds.qmom
    qmom_chyqmom_family.qmom
    cqmom_invalid_vandermonde_solver.qmom
    cqmom_missing_phase_space.qmom
    cqmom_invalid_conditioning_order.qmom
    cqmom_incomplete_tensor.qmom
    cqmom_invalid_family.qmom
    cqmom_hyperbolic_abscissa_bounds.qmom
    cqmom_hyperbolic_insufficient_moments.qmom
    cqmom_chyqmom_one_coordinate.qmom
    cqmom_chyqmom_not_last.qmom
    cqmom_chyqmom_hyperbolic_parent.qmom
    cqmom_chyqmom_abscissa_bounds.qmom
    cqmom_chyqmom_fixed.qmom
)

foreach(case_name IN LISTS configuration_failure_cases)
    get_filename_component(case_stem "${case_name}" NAME_WE)
    qmomkit_register_test_case(configuration_failures_verification "verification_configuration_${case_stem}" verification
        "${CMAKE_CURRENT_LIST_DIR}/${case_name}")
endforeach()

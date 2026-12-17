cmake_minimum_required(VERSION 3.16)

project(QMOMKitCqmom2DGeneralizedCatalystDeactivationWithMcExample LANGUAGES CXX)

find_package(QMOMKitMonteCarlo CONFIG REQUIRED)

add_executable(cqmom_2d_generalized_catalyst_deactivation_with_mc_example main.cpp physics.cpp sampling.cpp utilities.cpp)
target_link_libraries(
    cqmom_2d_generalized_catalyst_deactivation_with_mc_example
    PRIVATE
        qmomkit_monte_carlo::qmomkit_monte_carlo
)

add_executable(cqmom_2d_generalized_catalyst_deactivation_with_mc_mc_example main_mc.cpp physics.cpp sampling.cpp utilities.cpp)
target_link_libraries(
    cqmom_2d_generalized_catalyst_deactivation_with_mc_mc_example
    PRIVATE
        qmomkit_monte_carlo::qmomkit_monte_carlo
)

configure_file(generalized.qmom generalized.qmom COPYONLY)
configure_file(generalized_first.qmom generalized_first.qmom COPYONLY)
configure_file(classical.qmom classical.qmom COPYONLY)

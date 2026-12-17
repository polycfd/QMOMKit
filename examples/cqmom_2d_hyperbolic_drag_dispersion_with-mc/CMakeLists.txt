cmake_minimum_required(VERSION 3.16)

project(QMOMKitCqmom2DHyperbolicDragDispersionWithMcExample LANGUAGES CXX)

find_package(QMOMKitMonteCarlo CONFIG REQUIRED)

add_executable(cqmom_2d_hyperbolic_drag_dispersion_with_mc_example main.cpp physics.cpp sampling.cpp utilities.cpp)
target_link_libraries(
    cqmom_2d_hyperbolic_drag_dispersion_with_mc_example
    PRIVATE
        qmomkit_monte_carlo::qmomkit_monte_carlo
)

add_executable(cqmom_2d_hyperbolic_drag_dispersion_with_mc_mc_example main_mc.cpp particles_mc.cpp physics.cpp sampling.cpp utilities.cpp)
target_link_libraries(
    cqmom_2d_hyperbolic_drag_dispersion_with_mc_mc_example
    PRIVATE
        qmomkit_monte_carlo::qmomkit_monte_carlo
)

configure_file(velocity_first.qmom velocity_first.qmom COPYONLY)
configure_file(size_first.qmom size_first.qmom COPYONLY)

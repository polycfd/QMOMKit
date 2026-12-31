cmake_minimum_required(VERSION 3.16)

project(QMOMKitChyqmom3DPolydisperseSandDragWithMcExample LANGUAGES CXX)

find_package(QMOMKitMonteCarlo CONFIG REQUIRED)

add_executable(chyqmom_3d_polydisperse_sand_drag_with_mc_example main.cpp physics.cpp sampling.cpp utilities.cpp)
target_link_libraries(
    chyqmom_3d_polydisperse_sand_drag_with_mc_example
    PRIVATE
        qmomkit_monte_carlo::qmomkit_monte_carlo
)

add_executable(chyqmom_3d_polydisperse_sand_drag_with_mc_mc_example main_mc.cpp particles_mc.cpp physics.cpp sampling.cpp utilities.cpp)
target_link_libraries(
    chyqmom_3d_polydisperse_sand_drag_with_mc_mc_example
    PRIVATE
        qmomkit_monte_carlo::qmomkit_monte_carlo
)

configure_file(u_first.qmom u_first.qmom COPYONLY)
configure_file(v_first.qmom v_first.qmom COPYONLY)

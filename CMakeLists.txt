cmake_minimum_required(VERSION 3.14)
project(soft-crocoddyl)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(crocoddyl REQUIRED)
find_package(mim_solvers REQUIRED)

# Ensure pybind11 is available (use system or FetchContent)
find_package(pybind11 REQUIRED)


# Include headers
include_directories(include)

# Core dynamics library
add_library(softrobot
    src/action_model_inverted_pendulum.cpp
    src/action_model_soft_link.cpp
    src/action_model_r_soft_link.cpp
)

target_link_libraries(softrobot PUBLIC crocoddyl::crocoddyl)

target_include_directories(softrobot PUBLIC
  ${PROJECT_SOURCE_DIR}/include
)

set_target_properties(softrobot PROPERTIES POSITION_INDEPENDENT_CODE ON)

# Benchmark executable
add_executable(inverted_pendulum examples/inverted_pendulum_fddp.cpp)
target_link_libraries(inverted_pendulum softrobot ${CROCODDYL_LIBRARIES})

add_executable(soft_link examples/soft_link_fddp.cpp)
target_link_libraries(soft_link softrobot ${CROCODDYL_LIBRARIES})

add_executable(r_soft_link examples/r_soft_link_fddp.cpp)
target_link_libraries(r_soft_link softrobot ${CROCODDYL_LIBRARIES} mim_solvers::mim_solvers)

add_executable(cdm_fddp examples/cdm_fddp.cpp)
target_link_libraries(cdm_fddp softrobot ${CROCODDYL_LIBRARIES})

# Results scripts
add_executable(nominal_simulation results_scripts/nominal_simulation.cpp)
target_link_libraries(nominal_simulation softrobot ${CROCODDYL_LIBRARIES})

add_executable(disturbance_rejection results_scripts/disturbance_rejection.cpp)
target_link_libraries(disturbance_rejection softrobot ${CROCODDYL_LIBRARIES})

add_executable(model_robustness results_scripts/model_robustness.cpp)
target_link_libraries(model_robustness softrobot ${CROCODDYL_LIBRARIES})

add_executable(solver_comparison results_scripts/solver_comparison.cpp)
target_link_libraries(solver_comparison softrobot ${CROCODDYL_LIBRARIES} mim_solvers::mim_solvers)

add_executable(ndof_computation_time results_scripts/ndof_computation_time.cpp)
target_link_libraries(ndof_computation_time softrobot ${CROCODDYL_LIBRARIES})

add_executable(analytical_vs_numerical results_scripts/analytical_vs_numerical_derivatives.cpp)
target_link_libraries(analytical_vs_numerical softrobot ${CROCODDYL_LIBRARIES})

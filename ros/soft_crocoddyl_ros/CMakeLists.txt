cmake_minimum_required(VERSION 3.0.2)
project(soft_crocoddyl_ros)

# Set C++17 standard
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Set build type to Release if not specified
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

# Find catkin macros and libraries
find_package(catkin REQUIRED COMPONENTS
  roscpp
  std_msgs
  sensor_msgs
  geometry_msgs
  message_generation
)

# Find crocoddyl - check conda environment first if CONDA_PREFIX is set
if(DEFINED ENV{CONDA_PREFIX})
  set(CMAKE_PREFIX_PATH $ENV{CONDA_PREFIX} ${CMAKE_PREFIX_PATH})
endif()

find_package(crocoddyl REQUIRED)
find_package(Eigen3 REQUIRED)
find_package(Boost REQUIRED)

# Generate services
add_service_files(
  FILES
  NMPCControl.srv
)

generate_messages(
  DEPENDENCIES
  std_msgs
)

# Catkin package configuration
catkin_package(
  INCLUDE_DIRS include
  LIBRARIES ${PROJECT_NAME}
  CATKIN_DEPENDS roscpp std_msgs sensor_msgs geometry_msgs message_runtime
  DEPENDS crocoddyl
)

# Include directories
include_directories(
  include
  ${catkin_INCLUDE_DIRS}
  ${EIGEN3_INCLUDE_DIRS}
  ${Boost_INCLUDE_DIRS}
)

# Core dynamics library
add_library(${PROJECT_NAME}
    src/action_model_inverted_pendulum.cpp
    src/action_model_soft_link.cpp
    src/action_model_r_soft_link.cpp
)

target_link_libraries(${PROJECT_NAME} 
  ${catkin_LIBRARIES}
  crocoddyl::crocoddyl
  ${Boost_LIBRARIES}
)

target_include_directories(${PROJECT_NAME} PUBLIC
  ${PROJECT_SOURCE_DIR}/include
  ${EIGEN3_INCLUDE_DIRS}
)

set_target_properties(${PROJECT_NAME} PROPERTIES POSITION_INDEPENDENT_CODE ON)

# Example executables
add_executable(inverted_pendulum_example examples/inverted_pendulum_fddp.cpp)
target_link_libraries(inverted_pendulum_example ${PROJECT_NAME} ${catkin_LIBRARIES})

add_executable(soft_link_example examples/soft_link_fddp.cpp)
target_link_libraries(soft_link_example ${PROJECT_NAME} ${catkin_LIBRARIES})

add_executable(r_soft_link_example examples/r_soft_link_fddp.cpp)
target_link_libraries(r_soft_link_example ${PROJECT_NAME} ${catkin_LIBRARIES})

add_executable(cdm_fddp_example examples/cdm_fddp.cpp)
target_link_libraries(cdm_fddp_example ${PROJECT_NAME} ${catkin_LIBRARIES})

# NMPC Controller Node
add_executable(nmpc_controller_node src/nmpc_controller_node.cpp)
target_link_libraries(nmpc_controller_node 
  ${PROJECT_NAME} 
  ${catkin_LIBRARIES}
  crocoddyl::crocoddyl
)

# RSoftLink Simulator Node
add_executable(rsoft_link_simulator_node src/rsoft_link_simulator_node.cpp)
target_link_libraries(rsoft_link_simulator_node 
  ${PROJECT_NAME} 
  ${catkin_LIBRARIES}
  crocoddyl::crocoddyl
)

# Install targets
install(TARGETS ${PROJECT_NAME} inverted_pendulum_example soft_link_example r_soft_link_example cdm_fddp_example nmpc_controller_node rsoft_link_simulator_node
  ARCHIVE DESTINATION ${CATKIN_PACKAGE_LIB_DESTINATION}
  LIBRARY DESTINATION ${CATKIN_PACKAGE_LIB_DESTINATION}
  RUNTIME DESTINATION ${CATKIN_PACKAGE_BIN_DESTINATION}
)

install(DIRECTORY include/${PROJECT_NAME}/
  DESTINATION ${CATKIN_PACKAGE_INCLUDE_DESTINATION}
  FILES_MATCHING PATTERN "*.h" PATTERN "*.hpp" PATTERN "*.hxx"
)

install(DIRECTORY scripts/
  DESTINATION ${CATKIN_PACKAGE_BIN_DESTINATION}
  USE_SOURCE_PERMISSIONS
)
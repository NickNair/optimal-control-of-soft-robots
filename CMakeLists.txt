cmake_minimum_required(VERSION 3.14)
project(soft-crocoddyl)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Find Crocoddyl from your conda install
find_package(crocoddyl REQUIRED)


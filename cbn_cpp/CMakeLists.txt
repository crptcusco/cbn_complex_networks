cmake_minimum_required(VERSION 3.10)
project(cbn_cpp)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(OpenMP REQUIRED)

include_directories(include)

# Exclude main.cpp from core library to avoid multiple main definitions if any other executable is added
file(GLOB SOURCES "src/*.cpp")
list(REMOVE_ITEM SOURCES "${CMAKE_CURRENT_SOURCE_DIR}/src/main.cpp")

add_library(cbn_core ${SOURCES})
target_link_libraries(cbn_core PUBLIC OpenMP::OpenMP_CXX)

# The primary high-performance engine
add_executable(scientific_engine src/main.cpp)
target_link_libraries(scientific_engine cbn_core OpenMP::OpenMP_CXX)

# Optional verification tool (keeping it as it might be useful)
# add_executable(verify_cbn examples/verify_cbn.cpp)
# target_link_libraries(verify_cbn cbn_core OpenMP::OpenMP_CXX)

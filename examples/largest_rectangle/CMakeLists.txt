cmake_minimum_required(VERSION 3.18)
project(choi_largest_rectangle_example LANGUAGES CXX)

# A standalone consumer of the installed choi_exact package (issue #79). Point
# CMAKE_PREFIX_PATH at the prefixes where the library and its pedestrian_ray_shooting
# dependency were installed; see README.md.
find_package(choi_exact 0.2 CONFIG REQUIRED)

add_executable(largest_rectangle main.cpp)
target_link_libraries(largest_rectangle PRIVATE choi::choi)

enable_testing()
# The example doubles as a self-check: it exits 0 only when the known 4x3 case is exact.
add_test(NAME largest_rectangle_example COMMAND largest_rectangle)
cmake_minimum_required(VERSION 3.18)
project(choi_package_consumer LANGUAGES CXX)

find_package(choi_exact 0.2 CONFIG REQUIRED)

add_executable(choi_package_smoke main.cpp)
target_link_libraries(choi_package_smoke PRIVATE choi::choi)

enable_testing()
add_test(NAME choi_package_smoke COMMAND choi_package_smoke)

cmake_minimum_required(VERSION 3.19)

project(symmetry_toml_generation)

find_package(xdiag REQUIRED HINTS "../../install")
add_executable(main main.cpp)
target_link_libraries(main PRIVATE xdiag::xdiag)

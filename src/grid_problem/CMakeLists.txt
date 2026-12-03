add_subdirectory(src/geometry)
add_subdirectory(src/solutions)

add_library(grid_problem STATIC
    src/grid_problem.cpp
)

target_include_directories(grid_problem PUBLIC
    include
)

target_link_libraries(grid_problem PUBLIC
    common
    geometry
    solutions
)
option(GRID_PROBLEM_BUILD_TESTS "Build grid_problem tests" OFF)
if(GRID_PROBLEM_BUILD_TESTS)
    add_executable(grid_problem_tests tests/test_grid_problem.cpp)
    target_link_libraries(grid_problem_tests PRIVATE grid_problem)
endif()

add_library(
    geometry
    STATIC
    cartesian_uniform/src/cartesian_uniform.cpp
    cartesian_uniform/src/cartesian_vertex.cpp
    cartesian_uniform/src/cartesian_interaction.cpp
    cartesian_uniform/src/dim_iterator.cpp
    cartesian_uniform/src/cartesian_uniform_creation.cpp
    cartesian_uniform/src/cartesian_uniform_subdomain_creation.cpp
)

target_include_directories(
    geometry
    PUBLIC
    base_geometry/include
    cartesian_uniform/include
)

target_link_libraries(geometry PUBLIC common)
target_compile_features(geometry PUBLIC cxx_std_17)

option(GEOMETRY_BUILD_TESTS "Build geometry tests" OFF)
if(GEOMETRY_BUILD_TESTS)
    add_executable(geometry_tests tests/test_geometry.cpp)
    target_link_libraries(geometry_tests PRIVATE geometry)
endif()

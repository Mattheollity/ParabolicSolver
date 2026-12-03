find_package(MPI REQUIRED COMPONENTS CXX)

add_library(mpi_utils STATIC
    src/mpi_utils.cpp
)

target_include_directories(mpi_utils PUBLIC include)

target_link_libraries(mpi_utils PUBLIC
    common
    MPI::MPI_CXX
)
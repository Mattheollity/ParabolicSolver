#include "parabolic_solver.h"

#include <mpi.h>
#include <iostream>


int main(int argc, char ** argv)
{
    int provided = MPI_THREAD_SINGLE;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);

    if(provided<MPI_THREAD_FUNNELED)
    {
        std::cerr<<"MPI_THREAD_FUNNELED is not available"<<std::endl;
        MPI_Abort(MPI_COMM_WORLD, 1);
        return 1;
    }

    int rank;

    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    if(argc!=2)
    {
        if(rank==0)
        std::cerr<<"Usage: "<<argv[0]<<" <case_directory>\n";

        MPI_Finalize();

        return 1;
    }

    try
    {
        parabolic_solver solver(argv[1]);

        solver.setup_solver();

        solver.solve();
    }
    catch(const std::exception & e)
    {
        std::cerr<<"Rank "<<rank<<": "<<e.what()<<std::endl;
        MPI_Abort(MPI_COMM_WORLD, 1);
        return 1;
    }

    MPI_Finalize();

    return 0;
}
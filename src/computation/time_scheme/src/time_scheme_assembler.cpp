#include "time_scheme_assembler.h"

#include <mpi.h>
#include <algorithm>
#include <limits>
#include <stdexcept>
#include <cmath>


time_scheme_assembler::time_scheme_assembler(
    const grid_problem & gp_,
    const time_scheme_config & tsc_
) :
gp(gp_),
tsc(tsc_),
current_time(tsc.start_time)
{
    int initialized = 0;

    MPI_Initialized(&initialized);

    if(initialized)
    {
        MPI_Comm_rank(MPI_COMM_WORLD, &rank);
        MPI_Comm_size(MPI_COMM_WORLD, &process_count);
    }
}



void time_scheme_assembler::setup_solver(const space_matrix_assembler & sma, bool restore)
{
    int amount = setup_amount(sma);
    
    setup_boundary_solver(sma);
    distribute_subdomain_systems(sma, amount);

    if(!restore) restart_solver();
}

int time_scheme_assembler::setup_amount(const space_matrix_assembler & sma)
{
    int amount;

    if(rank==0)
    amount = sma.get_subdomain_systems().size();

    if(process_count>1)
    MPI_Bcast(&amount, 1, MPI_INT, 0, MPI_COMM_WORLD);

    if(amount==0)
    throw std::runtime_error("No subdomains");

    if(process_count>1 && process_count<amount+1)
    throw std::runtime_error("Not enough MPI processes");

    return amount;
}

void time_scheme_assembler::setup_boundary_solver(const space_matrix_assembler & sma)
{
    boundary_solver.reset();

    if(rank==0)
    {
        const auto & systems = sma.get_subdomain_systems();

        vector<int> boundary_sizes;
        boundary_sizes.reserve(systems.size());

        for(const subdomain_system & ss : systems)
        boundary_sizes.push_back(ss.bb.rows());

        boundary_solver = std::make_unique<time_step_boundary>(
            *tsc.scheme,
            sma.get_base_boundary_system(),
            boundary_sizes
        );
    }
}

void time_scheme_assembler::restart_solver()
{
    current_time = tsc.start_time;
    current_time_step = 0;

    setup_initial_values();
    next_values.resize(current_values.size());
    setup_T();
}

void time_scheme_assembler::setup_initial_values()
{
    if(rank==0) current_values = gp.get_initial_values();
    if(rank==0) setup_boundary_values();
    distribute_initial_values();
}

void time_scheme_assembler::setup_boundary_values()
{
    vector<subdomain_values> boundary_values = gp.get_boundary_values(current_time);

    for(int i=0; i<current_values.size(); i++)
    current_values[i].global_boundary = std::move(boundary_values[i].global_boundary);
}

void time_scheme_assembler::setup_T()
{
    if(current_time>=tsc.end_time)
    {
        T = 0.0;
        return;
    }

    T = std::min(compute_global_time_step(), tsc.end_time-current_time);
    rebuild_time_step_systems();
}

double time_scheme_assembler::compute_global_time_step() const
{
    double node_T = std::numeric_limits<double>::infinity();

    std::exception_ptr error;
    #pragma omp parallel for reduction(min:node_T) if(subdomains_solvers.size()>1)
    for(int i=0; i<subdomains_solvers.size(); i++)
    {
        try
        {
            double t = subdomains_solvers[i].compute_local_time_step(current_values[i]);
            if(!std::isfinite(t) || t<=0.0) throw simple_error("Invalid local time step");
            node_T = std::min(node_T, t);
        }
        catch(...)
        {
            #pragma omp critical
            {
                if(!error) error = std::current_exception();
            }
        }
    }
    if(error) std::rethrow_exception(error);

    double global_T = node_T;

    if(process_count>1)
    MPI_Allreduce(
        &node_T,
        &global_T,
        1,
        MPI_DOUBLE,
        MPI_MIN,
        MPI_COMM_WORLD
    );

    return global_T;
}

void time_scheme_assembler::rebuild_time_step_systems()
{
    std::exception_ptr error;
    #pragma omp parallel for if(subdomains_solvers.size()>1)
    for(int i=0; i<subdomains_solvers.size(); i++)
    {
        try {subdomains_solvers[i].setup_time_step_solver(T);}
        catch(...)
        {
            #pragma omp critical
            {
                if(!error) error = std::current_exception();
            }
        }
    }
    if(error) std::rethrow_exception(error);

    vector<vector<triplet>> schur = collect_schur_complements();

    if(rank==0)
    boundary_solver->rebuild_boundary_system(schur, T);
}



void time_scheme_assembler::time_step()
{
    if(current_time>=tsc.end_time) return;
    T_rebuild();
    compute_time_step();
}

void time_scheme_assembler::T_rebuild()
{
    double remaining_time = tsc.end_time-current_time;
    if(remaining_time<=0.0) return;

    double old_T = T;

    if(!tsc.scheme->static_time_step)
    T = compute_global_time_step();

    T = std::min(T, remaining_time);

    if(T!=old_T)
    rebuild_time_step_systems();
}

void time_scheme_assembler::compute_time_step()
{
    double next_time = current_time+T;

    if(rank==0)
    next_values = gp.get_boundary_values(next_time);

    distribute_global_boundary_values();

    vector<vect> rhs = collect_schur_rhs();
    if(rank==0)
    boundary_solver->solve(current_values,next_values,rhs);

    distribute_local_boundary_values();

    #pragma omp parallel for shared(subdomains_solvers, current_values, next_values)
    for(int i=0; i<subdomains_solvers.size(); i++)
    subdomains_solvers[i].solve(
        current_values[i],
        next_values[i]
    );

    collect_inner_values();

    current_values.swap(next_values);

    current_time = next_time;
    current_time_step++;
}
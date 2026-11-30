#ifndef TIME_SCHEME_ASSEMBLER_
#define TIME_SCHEME_ASSEMBLER_

#include "common.h"
#include "config_structures_ts.h"
#include "space_matrix_assembler.h"
#include "time_step_subdomain.h"
#include "time_step_boundary.h"

struct time_scheme_io;

class time_scheme_assembler
{
    friend time_scheme_io;

    const grid_problem & gp;
    const time_scheme_config & tsc;

    int rank = 0;
    int process_count = 1;

    int current_time_step = 0;

    double current_time;
    double T = 0.0;

    vector<time_step_subdomain> subdomains_solvers;
    unique_ptr<time_step_boundary> boundary_solver;

    vector<subdomain_values> current_values;
    vector<subdomain_values> next_values;



    public:
    time_scheme_assembler(const grid_problem & gp_, const time_scheme_config & tsc_);



    public:
    void setup_solver(const space_matrix_assembler & sma);
    private:
    int setup_amount(const space_matrix_assembler & sma);
    void setup_boundary_solver(const space_matrix_assembler & sma);
    void setup_subdomain_systems(const space_matrix_assembler & sma, int amount);

    public:
    void restart_solver();
    private:
    void setup_initial_values();
    void setup_boundary_values();
    
    void distribute_subdomain_systems(const space_matrix_assembler & sma, int amount);
    void distribute_subdomain_systems_main_part(const space_matrix_assembler & sma, int amount);
    void distribute_subdomain_systems_sub_part(const space_matrix_assembler & sma, int amount);
    void single_node_subdomain_systems(const space_matrix_assembler & sma, int amount);

    void distribute_initial_values();
    void distribute_initial_values_main_part();
    void distribute_initial_values_sub_part();

    void distribute_global_boundary_values();
    void distribute_local_boundary_values();

    void setup_T();
    double compute_global_time_step() const;
    void consider_another_local_time_step(double & another, int subdomain_index) const;



    public:
    void time_step();
    private:
    void T_rebuild();
    void rebuild_time_step_systems();
    inline void rebuild_time_step_systems(double newT)
    {
        this->T=newT;
        rebuild_time_step_systems();
    }

    vector<vector<triplet>> collect_schur_complements() const;

    void single_node_collect_schur_complements(vector<vector<triplet>> &) const;
    void collect_schur_complements_main_part(vector<vector<triplet>> &) const;
    void collect_schur_complements_sub_part(vector<vector<triplet>> &) const;

    vector<vect> collect_schur_rhs() const;

    void compute_time_step();
    void collect_inner_values();



    public:
    double get_current_time() const {return current_time;}
    int get_current_time_step() const {return current_time_step;}
};

#endif
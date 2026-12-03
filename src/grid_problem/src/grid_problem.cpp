#include "grid_problem.h"

#include <stdexcept>

grid_problem::grid_problem(
    unique_ptr<geometry> g,
    initial_boundary_config bc
) :
grid_geometry(std::move(g)),
boundary_conditions(std::move(bc))
{
    if(!grid_geometry)
    throw std::invalid_argument("Geometry is not defined");

    if(!boundary_conditions.y0)
    throw std::invalid_argument("Initial condition is not defined");

    if(!boundary_conditions.dirichlet_condition)
    throw std::invalid_argument("Boundary condition is not defined");
}



const vector<unique_ptr<subdomain_interaction>> & grid_problem::get_subdomain_interactions() const
{
    return grid_geometry->get_subdomain_interactions();
}



const interaction & grid_problem::get_base_boundary_interaction() const
{
    return grid_geometry->get_boundaries_interaction();
}



vector<subdomain_values> grid_problem::get_subdomain_values(double t) const
{
    if(t==0.0)
    return get_initial_values();

    return get_boundary_values(t);
}



vector<subdomain_values> grid_problem::get_initial_values() const
{
    vector<subdomain_values> values = get_boundary_values(0.0);

    const auto & interactions = get_subdomain_interactions();
    const initial_condition & y0 = *boundary_conditions.y0;

    for(int i=0; i<interactions.size(); i++)
    {
        const interaction & ii = interactions[i]->get_ii();
        const interaction & bb = interactions[i]->get_bb();
        subdomain_values & v = values[i];

        v.inner.resize(ii.get_output_size());
        v.local_boundary.resize(bb.get_output_size());

        for(int j=0; j<v.inner.size(); j++)
        v.inner[j] = y0(ii.get_output_coord(j));

        for(int j=0; j<v.local_boundary.size(); j++)
        v.local_boundary[j] = y0(bb.get_output_coord(j));
    }

    return values;
}



vector<subdomain_values> grid_problem::get_boundary_values(double t) const
{
    const auto & interactions = get_subdomain_interactions();
    vector<subdomain_values> values(interactions.size());

    const dirichlet & bc = *boundary_conditions.dirichlet_condition;

    for(int i=0; i<interactions.size(); i++)
    {
        const interaction & gi = interactions[i]->get_global_gi();
        vect & v = values[i].global_boundary;

        v.resize(gi.get_input_size());

        for(int j=0; j<v.size(); j++)
        v[j] = bc(gi.get_input_coord(j), t);
    }

    return values;
}

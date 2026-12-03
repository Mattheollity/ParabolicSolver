#include "cartesian_interaction.h"
#include <algorithm>

cartesian_vertex_interaction::cartesian_vertex_interaction(
    const cartesian_uniform & grid, int global_index_,
    vector<int> input_indexes_, vector<int> input_coord_indexes_
) :
    N(grid.gc.N), csum(grid.csum), origin(grid.gc.bbox.first), h(grid.h),
    global_index(global_index_), input_indexes(std::move(input_indexes_)),
    input_coord_indexes(std::move(input_coord_indexes_))
{}



point cartesian_vertex_interaction::coordinates(int i) const
{
    point p(N.size());

    for(int d=0; d<N.size(); d++)
    p[d] = origin[d]+((i/csum[d])%N[d])*h[d];

    return p;
}



point cartesian_vertex_interaction::get_output_coord() const
{
    return coordinates(global_index);
}



vector<point> cartesian_vertex_interaction::get_interacting_coords() const
{
    vector<point> coords;
    coords.reserve(2*N.size()+1);

    for(int d=0; d<N.size(); d++)
    if((global_index/csum[d])%N[d]+1<N[d])
    coords.push_back(coordinates(global_index+csum[d]));

    for(int d=0; d<N.size(); d++)
    if((global_index/csum[d])%N[d]>0)
    coords.push_back(coordinates(global_index-csum[d]));

    coords.push_back(coordinates(global_index));
    return coords;
}



cartesian_interaction::cartesian_interaction(
    const cartesian_uniform & grid_, int subdomain_index_,
    node_group input_group_, node_group output_group_
) :
    grid(grid_), subdomain_index(subdomain_index_),
    input_group(input_group_), output_group(output_group_),
    input_size(grid.group_amount(subdomain_index, input_group)),
    output_size(grid.group_amount(subdomain_index, output_group))
{}



cartesian_interaction::cartesian_interaction(const cartesian_uniform & grid_) :
    grid(grid_), subdomain_index(-1),
    input_group(node_group::boundary), output_group(node_group::boundary),
    input_size(0), output_size(0), boundary_offsets{0}
{
    for(int s=0; s<grid.subdomains.size(); s++)
    boundary_offsets.push_back(boundary_offsets.back()+grid.group_amount(s, node_group::boundary));

    input_size = output_size = boundary_offsets.back();
}



int cartesian_interaction::input_index(int i) const
{
    if(i<0 || i>=input_size) throw simple_error("Invalid input index");

    if(subdomain_index!=-1) return grid.group_index(subdomain_index, input_group, i);

    int s = std::upper_bound(boundary_offsets.begin(), boundary_offsets.end(), i)
            -boundary_offsets.begin()-1;
    return grid.group_index(s, node_group::boundary, i-boundary_offsets[s]);
}



int cartesian_interaction::output_index(int i) const
{
    if(i<0 || i>=output_size) throw simple_error("Invalid output index");

    if(subdomain_index!=-1) return grid.group_index(subdomain_index, output_group, i);
    return input_index(i);
}



point cartesian_interaction::get_input_coord(int i) const
{
    return cartesian_vertex(input_index(i), grid).get_coordinates();
}



point cartesian_interaction::get_output_coord(int i) const
{
    return cartesian_vertex(output_index(i), grid).get_coordinates();
}



unique_ptr<vertex_interaction> cartesian_interaction::get_vertex_interaction(int i) const
{
    int global = output_index(i);
    cartesian_vertex v(global, grid);
    vector<int> nodes = v.get_neighbors();
    nodes.push_back(global);

    vector<int> indexes, coords;
    indexes.reserve(nodes.size());
    coords.reserve(nodes.size());

    int s = subdomain_index;
    if(s==-1) s = v.get_subdomain();

    for(int j=0; j<nodes.size(); j++)
    {
        int k = -1;

        if(subdomain_index!=-1)
        k = grid.find_group_index(s, input_group, nodes[j]);
        else
        {
            int ns = cartesian_vertex(nodes[j], grid).get_subdomain();
            if(ns==-1 || ns==s) continue;

            k = grid.find_group_index(ns, node_group::boundary, nodes[j]);
            if(k<0) throw simple_error("Missing interface node");
            k += boundary_offsets[ns];
        }

        if(k<0) continue;
        indexes.push_back(k);
        coords.push_back(j);
    }

    return std::make_unique<cartesian_vertex_interaction>(
        grid, global, std::move(indexes), std::move(coords));
}



cartesian_subdomain_interaction::cartesian_subdomain_interaction(
    const cartesian_uniform & grid, int s
) :
    ii(grid, s, cartesian_uniform::node_group::inner, cartesian_uniform::node_group::inner),
    ib(grid, s, cartesian_uniform::node_group::inner, cartesian_uniform::node_group::boundary),
    bi(grid, s, cartesian_uniform::node_group::boundary, cartesian_uniform::node_group::inner),
    bb(grid, s, cartesian_uniform::node_group::boundary, cartesian_uniform::node_group::boundary),
    global_gi(grid, s, cartesian_uniform::node_group::global_boundary, cartesian_uniform::node_group::inner),
    global_gb(grid, s, cartesian_uniform::node_group::global_boundary, cartesian_uniform::node_group::boundary)
{}



void cartesian_uniform::setup_interactions()
{
    subdomain_intr.resize(subdomains.size());
    vector<std::exception_ptr> errors(subdomains.size());

    #pragma omp parallel for schedule(static) if(subdomains.size()>1)
    for(int s=0; s<subdomains.size(); s++)
    {
        try
        {
            subdomain_intr[s] = std::make_unique<cartesian_subdomain_interaction>(*this, s);
        }
        catch(...)
        {
            errors[s] = std::current_exception();
        }
    }

    for(const auto & error : errors)
    if(error) std::rethrow_exception(error);

    boundaries_intr = std::make_unique<cartesian_interaction>(*this);
}

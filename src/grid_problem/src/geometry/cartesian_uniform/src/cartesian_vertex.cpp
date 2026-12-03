#include "cartesian_vertex.h"
#include "cartesian_uniform.h"

cartesian_vertex::cartesian_vertex(int index_, const cartesian_uniform & grid_) :
    grid(grid_)
{
    index = index_;

    if(index<0 || index>=grid.amount)
    throw simple_error("Invalid vertex index");
}



int cartesian_vertex::get_integer_coordinate(int d) const
{
    return (index/grid.csum[d])%grid.gc.N[d];
}



voxel_point cartesian_vertex::get_integer_coordinates() const
{
    voxel_point p(grid.gc.dim);

    for(int d=0; d<grid.gc.dim; d++)
    p[d] = get_integer_coordinate(d);

    return p;
}



int cartesian_vertex::get_subdomain() const
{
    return grid.find_subdomain(index);
}



point cartesian_vertex::get_coordinates() const
{
    point p(grid.gc.dim);

    for(int d=0; d<grid.gc.dim; d++)
    p[d] = grid.gc.bbox.first[d]+get_integer_coordinate(d)*grid.h[d];

    return p;
}



vector<int> cartesian_vertex::get_neighbors() const
{
    vector<int> neighbors;
    neighbors.reserve(2*grid.gc.dim);

    for(int d=0; d<grid.gc.dim; d++)
    if(get_integer_coordinate(d)+1<grid.gc.N[d])
    neighbors.push_back(index+grid.csum[d]);

    for(int d=0; d<grid.gc.dim; d++)
    if(get_integer_coordinate(d)>0)
    neighbors.push_back(index-grid.csum[d]);

    return neighbors;
}



int cartesian_vertex::get_neighbors_amount() const
{
    int amount = 0;

    for(int d=0; d<grid.gc.dim; d++)
    {
        int i = get_integer_coordinate(d);
        amount += (i>0)+(i+1<grid.gc.N[d]);
    }

    return amount;
}



bool cartesian_vertex::is_global_boundary() const
{
    return get_neighbors_amount()!=2*grid.gc.dim;
}



bool cartesian_vertex::is_subdomain_boundary() const
{
    int s = get_subdomain();

    if(s==-1) return false;

    for(int i : get_neighbors())
    {
        int ns = cartesian_vertex(i, grid).get_subdomain();

        if(ns!=-1 && ns!=s) return true;
    }

    return false;
}

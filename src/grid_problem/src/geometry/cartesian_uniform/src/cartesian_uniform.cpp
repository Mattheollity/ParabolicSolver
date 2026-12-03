#include "cartesian_uniform.h"
#include <limits>

cartesian_uniform::cartesian_uniform(const grid_config & gc_) :
    gc(gc_)
{
    setup_parameters();
    setup_subdomains();

    // Only integer subdomain bounds are needed after discretization.
    vector<pair<point, point>>().swap(gc.subdomains);

    setup_interactions();
}



void cartesian_uniform::setup_parameters()
{
    if(gc.dim<=0 || gc.N.size()!=gc.dim ||
       gc.bbox.first.size()!=gc.dim || gc.bbox.second.size()!=gc.dim)
    throw simple_error("Invalid grid dimensions");

    h.resize(gc.dim);
    csum.resize(gc.dim);
    amount = 1;

    for(int d=0; d<gc.dim; d++)
    {
        if(gc.N[d]<2 || !std::isfinite(gc.bbox.first[d]) ||
           !std::isfinite(gc.bbox.second[d]) || !(gc.bbox.second[d]>gc.bbox.first[d]))
        throw simple_error("Invalid grid parameters");

        if(amount>std::numeric_limits<int>::max()/gc.N[d])
        throw simple_error("Grid is too large");

        csum[d] = amount;
        amount *= gc.N[d];
        h[d] = (gc.bbox.second[d]-gc.bbox.first[d])/(gc.N[d]-1);

        if(!std::isfinite(h[d]) || h[d]<=0)
        throw simple_error("Invalid grid step");
    }
}

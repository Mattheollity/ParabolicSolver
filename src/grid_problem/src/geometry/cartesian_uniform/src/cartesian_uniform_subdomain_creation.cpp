#include "cartesian_uniform.h"
#include <algorithm>
#include <cstdint>

void cartesian_uniform::setup_subdomains()
{
    if(gc.subdomains.size()>static_cast<std::size_t>(amount))
    throw simple_error("Too many subdomains");

    subdomains.resize(gc.subdomains.size());
    vector<std::exception_ptr> errors(subdomains.size());

    #pragma omp parallel for schedule(static) if(subdomains.size()>1)
    for(int i=0; i<subdomains.size(); i++)
    {
        try
        {
            subdomains[i] = setup_subdomain_N_bbox(gc.subdomains[i]);

            if(box_amount(subdomains[i])==0)
            throw simple_error("Empty subdomain");
        }
        catch(...)
        {
            errors[i] = std::current_exception();
        }
    }

    for(const auto & error : errors)
    if(error) std::rethrow_exception(error);

    int overlap = 0;
    std::int64_t covered = 0;

    #pragma omp parallel for reduction(|:overlap) reduction(+:covered) schedule(static) if(subdomains.size()>1)
    for(int i=0; i<subdomains.size(); i++)
    {
        covered += box_amount(subdomains[i]);

        for(int j=0; j<i; j++)
        {
            const auto & a = subdomains[i];
            const auto & b = subdomains[j];
            bool common = true;

            for(int d=0; d<gc.dim; d++)
            if(a.first[d]>=b.second[d] || b.first[d]>=a.second[d])
            {
                common = false;
                break;
            }

            if(common) overlap = 1;
        }
    }

    int expected = 1;
    for(int n : gc.N) expected *= n-2;

    if(overlap) throw simple_error("Subdomains have common vertices");
    if(covered!=expected) throw simple_error("Internal vertex has no subdomain");
}



cartesian_uniform::integer_bbox cartesian_uniform::setup_subdomain_N_bbox(
    const pair<point, point> & bbox_
) const
{
    const point & a = bbox_.first;
    const point & b = bbox_.second;

    if(a.size()!=gc.dim || b.size()!=gc.dim)
    throw simple_error("Invalid subdomain dimensions");

    voxel_point va(gc.dim), vb(gc.dim);

    for(int d=0; d<gc.dim; d++)
    {
        if(!std::isfinite(a[d]) || !std::isfinite(b[d]) || a[d]>b[d])
        throw simple_error("Invalid subdomain bounds");

        double A = std::clamp(a[d], gc.bbox.first[d], gc.bbox.second[d]);
        double B = std::clamp(b[d], gc.bbox.first[d], gc.bbox.second[d]);

        va[d] = std::clamp(int(std::round((A-gc.bbox.first[d])/h[d])), 1, gc.N[d]-1);
        vb[d] = std::clamp(int(std::round((B-gc.bbox.first[d])/h[d])), 1, gc.N[d]-1);
    }

    return {va, vb};
}

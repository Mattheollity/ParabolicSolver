#include "grid_problem.h"
#include "cartesian_uniform.h"
#include <cassert>
#include <cmath>

struct test_initial : initial_condition
{
    double operator()(const point & p) const override
    {
        double result = 1.0;
        for(int d=0; d<p.size(); d++) result += (d+1)*p[d];
        return result;
    }
};

struct test_boundary : dirichlet
{
    double operator()(const point & p, double t) const override
    {
        return test_initial()(p)+t;
    }
};

void check(double value, double expected)
{
    if(std::abs(value-expected)>1e-12)
    throw std::runtime_error("Unexpected value");
}

void test(int dim, bool split)
{
    grid_config gc{};
    gc.dim = dim;
    gc.N = voxel_point(dim, 7);
    gc.bbox = {point(dim, 0), point(dim, 1)};
    gc.try_to_import = true;
    gc.subdomains.push_back(gc.bbox);
    if(split)
    {
        gc.subdomains.push_back(gc.bbox);
        gc.subdomains[0].second[0] = 0.5;
        gc.subdomains[1].first[0] = 0.5;
    }

    initial_boundary_config bc;
    bc.y0 = std::make_unique<test_initial>();
    bc.dirichlet_condition = std::make_unique<test_boundary>();
    grid_problem gp(std::make_unique<cartesian_uniform>(gc), std::move(bc));

    const auto & interactions = gp.get_subdomain_interactions();
    auto initial = gp.get_initial_values();
    auto boundary = gp.get_boundary_values(0.25);
    auto initial_again = gp.get_subdomain_values(0.0);
    auto boundary_again = gp.get_subdomain_values(0.25);
    int inner_amount = 0, boundary_amount = 0;
    int face = 1;
    for(int d=1; d<dim; d++) face *= 5;

    for(int s=0; s<interactions.size(); s++)
    {
        const auto & si = *interactions[s];
        const auto & ii = si.get_ii();
        const auto & bb = si.get_bb();
        const auto & gi = si.get_global_gi();
        const auto & gb = si.get_global_gb();
        const auto & v = initial[s];
        if(v.inner.size()!=ii.get_output_size() ||
           v.local_boundary.size()!=bb.get_output_size() ||
           v.global_boundary.size()!=gi.get_input_size() ||
           v.global_boundary.size()!=gb.get_input_size() ||
           boundary[s].inner.size()!=0 || boundary[s].local_boundary.size()!=0)
        throw std::runtime_error("Unexpected vector sizes");
        inner_amount += v.inner.size();
        boundary_amount += v.local_boundary.size();

        for(int j=0; j<v.inner.size(); j++)
        {
            check(v.inner[j], test_initial()(ii.get_output_coord(j)));
            check(initial_again[s].inner[j], v.inner[j]);
        }
        for(int j=0; j<v.local_boundary.size(); j++)
        check(v.local_boundary[j], test_initial()(bb.get_output_coord(j)));
        for(int j=0; j<v.global_boundary.size(); j++)
        {
            check(v.global_boundary[j], test_boundary()(gi.get_input_coord(j), 0.0));
            check(boundary[s].global_boundary[j], test_boundary()(gb.get_input_coord(j), 0.25));
            check(boundary_again[s].global_boundary[j], v.global_boundary[j]+0.25);
        }
    }
    if(inner_amount+boundary_amount!=5*face ||
       boundary_amount!=(split ? 2*face : 0) ||
       gp.get_base_boundary_interaction().get_output_size()!=boundary_amount)
    throw std::runtime_error("Unexpected node counts");
}

int main()
{
    for(int d=1; d<=3; d++)
    {
        test(d,false);
        test(d,true);
    }
    std::cout<<"grid_problem tests passed\n";
}

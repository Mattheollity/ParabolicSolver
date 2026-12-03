#ifndef CARTESIAN_INTERACTION_
#define CARTESIAN_INTERACTION_

#include "cartesian_uniform.h"

class cartesian_vertex_interaction : public vertex_interaction
{
    // Self-contained row. Only the parameters needed for coordinates are copied.
    voxel_point N;
    vector<int> csum;
    point origin, h;
    int global_index;
    vector<int> input_indexes, input_coord_indexes;

    point coordinates(int i) const;

    public:

    cartesian_vertex_interaction(const cartesian_uniform & grid, int global_index_,
                                 vector<int> input_indexes_, vector<int> input_coord_indexes_);

    point get_output_coord() const override;
    vector<point> get_interacting_coords() const override;
    const vector<int> & get_input_indexes() const override {return input_indexes;}
    const vector<int> & get_input_coord_indexes() const override {return input_coord_indexes;}
};

class cartesian_interaction : public interaction
{
    using node_group = cartesian_uniform::node_group;

    const cartesian_uniform & grid;
    int subdomain_index;
    node_group input_group, output_group;
    int input_size, output_size;

    // Only the global interface block needs offsets, one per subdomain.
    vector<int> boundary_offsets;

    int input_index(int i) const;
    int output_index(int i) const;

    public:

    cartesian_interaction(const cartesian_uniform & grid_, int subdomain_index_,
                          node_group input_group_, node_group output_group_);
    cartesian_interaction(const cartesian_uniform & grid_);

    int get_input_size() const override {return input_size;}
    int get_output_size() const override {return output_size;}
    point get_input_coord(int i) const override;
    point get_output_coord(int i) const override;
    unique_ptr<vertex_interaction> get_vertex_interaction(int i) const override;
};

class cartesian_subdomain_interaction : public subdomain_interaction
{
    cartesian_interaction ii, ib, bi, bb, global_gi, global_gb;

    public:

    cartesian_subdomain_interaction(const cartesian_uniform & grid, int s);

    const interaction & get_ii() const override {return ii;}
    const interaction & get_ib() const override {return ib;}
    const interaction & get_bi() const override {return bi;}
    const interaction & get_bb() const override {return bb;}
    const interaction & get_global_gi() const override {return global_gi;}
    const interaction & get_global_gb() const override {return global_gb;}
};

#endif

#ifndef CARTESIAN_UNIFORM_
#define CARTESIAN_UNIFORM_

#include "geometry.h"
#include "config_structures.h"
#include "cartesian_vertex.h"

class cartesian_uniform : public geometry
{
    friend class cartesian_vertex;
    friend class cartesian_interaction;
    friend class cartesian_vertex_interaction;
    friend class cartesian_subdomain_interaction;

    using integer_bbox = pair<voxel_point, voxel_point>;
    enum class node_group {inner, boundary, global_boundary};

    grid_config gc;
    point h;
    vector<int> csum;
    int amount = 0;
    vector<integer_bbox> subdomains;

    vector<unique_ptr<subdomain_interaction>> subdomain_intr;
    unique_ptr<interaction> boundaries_intr;

    void setup_parameters();
    void setup_subdomains();
    void setup_interactions();
    integer_bbox setup_subdomain_N_bbox(const pair<point, point> & bbox_) const;

    int find_subdomain(int i) const;

    // All boxes are half-open. No node lists are materialized.
    int box_amount(const integer_bbox & box) const;
    int box_rank(const integer_bbox & box, int i) const;
    int box_index(const integer_bbox & box, int i) const;
    bool box_contains(const integer_bbox & box, int i) const;
    integer_bbox inner_bbox(int s) const;
    integer_bbox global_face_bbox(int s, int d, bool upper) const;
    int group_rank(int s, node_group group, int i) const;
    int group_amount(int s, node_group group) const;
    int group_index(int s, node_group group, int i) const;
    int find_group_index(int s, node_group group, int i) const;

    public:

    cartesian_uniform(const grid_config & gc_);
    cartesian_uniform(const cartesian_uniform &) = delete;
    cartesian_uniform & operator=(const cartesian_uniform &) = delete;
    cartesian_uniform(cartesian_uniform &&) = delete;
    cartesian_uniform & operator=(cartesian_uniform &&) = delete;

    const vector<unique_ptr<subdomain_interaction>> &
    get_subdomain_interactions() const override {return subdomain_intr;}

    const interaction & get_boundaries_interaction() const override
    {return *boundaries_intr;}
};

#endif

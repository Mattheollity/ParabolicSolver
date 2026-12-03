#ifndef CARTESIAN_VERTEX_
#define CARTESIAN_VERTEX_

#include "vertex.h"

class cartesian_uniform;

class cartesian_vertex : public vertex
{
    const cartesian_uniform & grid;

    public:

    cartesian_vertex(int index_, const cartesian_uniform & grid_);

    int get_subdomain() const override;
    point get_coordinates() const override;
    vector<int> get_neighbors() const override;

    int get_integer_coordinate(int d) const;
    voxel_point get_integer_coordinates() const;
    int get_neighbors_amount() const;
    bool is_global_boundary() const;
    bool is_subdomain_boundary() const;
};

#endif

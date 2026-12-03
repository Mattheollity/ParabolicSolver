#ifndef INTERACTIONS_
#define INTERACTIONS_

#include "common.h"

class vertex_interaction
{
    public:

    virtual point get_output_coord() const = 0;
    virtual vector<point> get_interacting_coords() const = 0;
    virtual const vector<int> & get_input_indexes() const = 0;
    virtual const vector<int> & get_input_coord_indexes() const = 0;

    virtual ~vertex_interaction() = default;
};

class interaction
{
    public:

    virtual int get_input_size() const = 0;
    virtual int get_output_size() const = 0;

    virtual point get_input_coord(int i) const = 0;
    virtual point get_output_coord(int i) const = 0;
    virtual unique_ptr<vertex_interaction> get_vertex_interaction(int i) const = 0;

    virtual ~interaction() = default;
};

class subdomain_interaction
{
    public:

    virtual const interaction & get_ii() const = 0;
    virtual const interaction & get_ib() const = 0;
    virtual const interaction & get_bi() const = 0;
    virtual const interaction & get_bb() const = 0;
    virtual const interaction & get_global_gi() const = 0;
    virtual const interaction & get_global_gb() const = 0;

    virtual ~subdomain_interaction() = default;
};

#endif

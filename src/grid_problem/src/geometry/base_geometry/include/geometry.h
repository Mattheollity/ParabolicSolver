#ifndef GEOMETRY_
#define GEOMETRY_

#include "interactions.h"

class geometry
{
    public:

    virtual const vector<unique_ptr<subdomain_interaction>> &
    get_subdomain_interactions() const = 0;

    virtual const interaction & get_boundaries_interaction() const = 0;

    virtual ~geometry() = default;
};

#endif

#ifndef VERTEX_
#define VERTEX_

#include "common.h"

class vertex
{
    public:

    int index = -1;

    virtual int get_subdomain() const = 0;
    virtual point get_coordinates() const = 0;
    virtual vector<int> get_neighbors() const = 0;

    virtual ~vertex() = default;
};

#endif

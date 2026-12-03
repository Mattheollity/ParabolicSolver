#ifndef GEOMETRY_IO_
#define GEOMETRY_IO_

#include "geometry.h"
#include "config_structures.h"

class geometry_io
{
    public:

    virtual bool requires_storage() const = 0;
    virtual bool can_import(string path) const = 0;

    virtual unique_ptr<geometry> create_geometry(const grid_config & gc) const = 0;
    virtual unique_ptr<geometry> import_geometry(const grid_config & gc, string path) const = 0;
    virtual void export_geometry(const geometry & g, string path) const = 0;

    virtual ~geometry_io() = default;
};

#endif

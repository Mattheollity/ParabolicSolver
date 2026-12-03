#ifndef CARTESIAN_UNIFORM_IO_
#define CARTESIAN_UNIFORM_IO_

#include "geometry_io.h"

class cartesian_uniform_io : public geometry_io
{
    public:

    bool requires_storage() const override;
    bool can_import(string path) const override;

    unique_ptr<geometry> create_geometry(const grid_config & gc) const override;
    unique_ptr<geometry> import_geometry(const grid_config & gc, string path) const override;
    void export_geometry(const geometry & g, string path) const override;
};

grid_config load_grid(string CASE_DIR);
void write_grid(string CASE_DIR, const grid_config & gc);

#endif

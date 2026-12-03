#pragma once

#include <array>
#include <filesystem>
#include <vector>
#include "geometry.h"

class field_reader
{
    unique_ptr<geometry> grid_geometry;
    int dim = 0;
    std::size_t amount = 0;
    std::size_t vtk_index(const point & p) const;
    std::filesystem::path directory;
    double boundary_value;

    public:

    struct Grid
    {
        std::array<std::size_t, 3> dimensions;
        std::array<double, 3> origin, spacing;
    };

    struct Field
    {
        int step;
        double time;
        double T;
        std::vector<double> values;
    };

    Grid grid;

    field_reader(const std::filesystem::path & case_dir);

    std::vector<int> find_steps() const;

    Field readField(int step) const;
};

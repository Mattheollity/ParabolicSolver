#include "field_reader.h"
#include "cartesian_uniform_io.h"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>

namespace fs = std::filesystem;
using std::vector;
using std::string;

namespace
{
    std::ifstream open_file(const fs::path & path)
    {
        std::ifstream file(path);
        if(!file) throw std::runtime_error("Cannot open "+path.string());
        return file;
    }

    void expect(std::istream & file, const string & name)
    {
        string field;
        if(!(file>>field) || field!=name)
        throw std::runtime_error("Expected "+name);
    }

    template<typename T>
    T read(std::istream & file)
    {
        T value;
        if(!(file>>value)) throw std::runtime_error("Invalid file data");
        return value;
    }

    int count(std::istream & file)
    {
        int n = read<int>(file);
        if(n<0) throw std::runtime_error("Negative count");
        return n;
    }

    double real(std::istream & file)
    {
        double x = read<double>(file);
        if(!std::isfinite(x)) throw std::runtime_error("Non-finite value");
        return x;
    }

    void end_file(std::istream & file)
    {
        file>>std::ws;
        if(!file.eof()) throw std::runtime_error("Unexpected trailing data");
    }

    bool close(double a, double b)
    {
        return std::abs(a-b)<=1e-12*std::max({1.0, std::abs(a), std::abs(b)});
    }
}


field_reader::field_reader(const fs::path & case_dir)
{
    auto wc = open_file(case_dir/"writter");
    expect(wc, "write_interval(steps)");
    count(wc);
    expect(wc, "write_dir");
    directory = read<string>(wc);
    if(directory.is_relative()) directory = case_dir/directory;

    auto bc = open_file(case_dir/"zero_boundary");
    expect(bc, "y0");
    read<string>(bc);
    expect(bc, "boundary_type");
    if(read<string>(bc)!="const_dirichlet")
    throw std::runtime_error("Only const_dirichlet is supported");
    expect(bc, "boundary");
    read<string>(bc);
    expect(bc, "const_dirichlet_settings");
    expect(bc, "C");
    boundary_value = real(bc);

    grid_config gc = load_grid(case_dir.string());
    dim = gc.dim;
    if(dim<1 || dim>3) throw std::runtime_error("VTI supports 1–3 dimensions");
    cartesian_uniform_io gio;
    grid_geometry = gio.create_geometry(gc);

    grid.dimensions = {1, 1, 1};
    grid.origin = {0., 0., 0.};
    grid.spacing = {1., 1., 1.};
    amount = 1;
    for(int d=0; d<dim; d++)
    {
        grid.dimensions[d] = gc.N[d];
        grid.origin[d] = gc.bbox.first[d];
        grid.spacing[d] = (gc.bbox.second[d]-gc.bbox.first[d])/(gc.N[d]-1);
        amount *= grid.dimensions[d];
    }
}


std::size_t field_reader::vtk_index(const point & p) const
{
    std::size_t result = 0, stride = 1;
    for(int d=0; d<dim; d++)
    {
        long long i = std::llround((p[d]-grid.origin[d])/grid.spacing[d]);
        if(i<0 || static_cast<std::size_t>(i)>=grid.dimensions[d])
        throw std::runtime_error("Invalid grid coordinate");
        result += i*stride;
        stride *= grid.dimensions[d];
    }
    return result;
}


vector<int> field_reader::find_steps() const
{
    vector<int> steps;
    for(const auto & entry : fs::directory_iterator(directory))
    {
        if(!entry.is_directory()) continue;
        string name = entry.path().filename().string();
        int step;
        auto result = std::from_chars(name.data(), name.data()+name.size(), step);
        if(result.ec!=std::errc() || result.ptr!=name.data()+name.size() ||
           step<0 || std::to_string(step)!=name) continue;
        if(fs::is_regular_file(entry.path()/"solution")) steps.push_back(step);
    }
    std::sort(steps.begin(), steps.end());
    if(steps.empty()) throw std::runtime_error("No saved time layers");
    return steps;
}


field_reader::Field field_reader::readField(int step) const
{
    auto file = open_file(directory/std::to_string(step)/"solution");
    Field field;
    expect(file, "time_step");
    field.step = count(file);
    if(field.step!=step) throw std::runtime_error("Time step mismatch");
    expect(file, "time");
    field.time = real(file);
    expect(file, "T");
    field.T = real(file);
    if(field.T<0 || (step>0 && field.T==0)) throw std::runtime_error("Invalid time step");
    expect(file, "amount");
    const auto & subdomains = grid_geometry->get_subdomain_interactions();
    if(count(file)!=static_cast<int>(subdomains.size()))
    throw std::runtime_error("Subdomain count mismatch");

    field.values.assign(amount, boundary_value);

    auto read_values = [&](const string & name, const interaction & intr, bool input)
    {
        expect(file, name);
        int n = input ? intr.get_input_size() : intr.get_output_size();
        if(count(file)!=n) throw std::runtime_error("Invalid "+name+" vector size");
        for(int j=0; j<n; j++)
        {
            double value = real(file);
            std::size_t k = vtk_index(input ? intr.get_input_coord(j) : intr.get_output_coord(j));
            if(input && !close(value, boundary_value))
            throw std::runtime_error("Conflicting boundary values");
            field.values[k] = value;
        }
    };

    for(int i=0; i<subdomains.size(); i++)
    {
        expect(file, "subdomain");
        if(count(file)!=i) throw std::runtime_error("Subdomain order mismatch");
        const auto & s = *subdomains[i];
        read_values("inner", s.get_ii(), false);
        read_values("local_boundary", s.get_bb(), false);
        read_values("global_boundary", s.get_global_gi(), true);
    }
    end_file(file);
    return field;
}

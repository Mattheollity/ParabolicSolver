#include "cartesian_uniform_io.h"
#include "cartesian_uniform.h"

bool cartesian_uniform_io::requires_storage() const
{
    return false;
}



bool cartesian_uniform_io::can_import(string) const
{
    return true;
}



unique_ptr<geometry> cartesian_uniform_io::create_geometry(const grid_config & gc) const
{
    return std::make_unique<cartesian_uniform>(gc);
}



unique_ptr<geometry> cartesian_uniform_io::import_geometry(const grid_config & gc, string) const
{
    return create_geometry(gc);
}



void cartesian_uniform_io::export_geometry(const geometry &, string) const
{}

#include "basic_io.h"
#include <iomanip>
#include <limits>

namespace
{
    template<typename T>
    void write_vector_values(const vector<T> & v, std::ofstream & file)
    {
        for(const T & x : v) file<<x<<" ";
        file<<"\n";
    }
}

grid_config load_grid(string CASE_DIR)
{
    auto file = load_file(
        (fs::path(CASE_DIR)/"grid").string()
    );

    grid_config gc;

    gc.try_to_import = load_bool("try_to_import", file);
    gc.pass_creationg = load_bool("pass_creation", file);

    gc.dim = load_int("dim", file);

    gc.bbox = load_pair_of_vectors<double>(
        "bbox", gc.dim, file
    );

    gc.N = load_vector<int>("N", gc.dim, file);

    expected_section("subdomains", file);

    int amount = load_int("amount_of_subdomains", file);

    if(amount<0)
    throw simple_error("Invalid amount of subdomains");

    gc.subdomains.resize(amount);

    for(int i=0; i<amount; i++)
    gc.subdomains[i] = load_pair_of_vectors<double>(
        "subdomain_"+to_string(i),
        gc.dim,
        file
    );

    return gc;
}



void write_grid(
    string CASE_DIR,
    const grid_config & gc
)
{
    fs::create_directories(CASE_DIR);
    std::ofstream file(fs::path(CASE_DIR)/"grid");
    if(!file) throw simple_error("Cannot write grid configuration");
    file<<std::setprecision(std::numeric_limits<double>::max_digits10);

    file<<"try_to_import "<<gc.try_to_import<<"\n";
    file<<"pass_creation "<<gc.pass_creationg<<"\n";

    file<<"dim "<<gc.dim<<"\n";

    file<<"bbox\n";

    write_vector_values(gc.bbox.first, file);
    write_vector_values(gc.bbox.second, file);

    file<<"N ";

    write_vector_values(gc.N, file);



    file<<"subdomains\n";
    file<<"amount_of_subdomains "<<gc.subdomains.size()<<"\n";

    for(int i=0; i<gc.subdomains.size(); i++)
    {
        file<<"subdomain_"<<i<<"\n";

        write_vector_values(gc.subdomains[i].first, file);
        write_vector_values(gc.subdomains[i].second, file);
    }
    file.close();
    if(!file) throw simple_error("Cannot write grid configuration");
}

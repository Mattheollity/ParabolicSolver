#include "space_matrix_assembler_io.h"
#include "configs_io.h"


namespace
{
    void check_matrix_size(
        const spmat & m,
        const interaction & intr
    )
    {
        if(m.rows()!=intr.get_output_size() ||
           m.cols()!=intr.get_input_size())
        throw simple_error("Invalid spatial matrix size");
    }
}



bool space_matrix_assembler_io::can_import(
    string path, const grid_config & gc,
    const space_scheme_config & ssc
) const
{
    if(!fs::is_regular_file(path+"/format") ||
       !fs::is_regular_file(path+"/grid") ||
       !fs::is_regular_file(path+"/space_scheme") ||
       !fs::is_regular_file(path+"/base_boundary_system"))
    return false;

    auto format = load_file(path+"/format");
    string version;
    if(!(format>>version) || version!="schurdd_spatial_v2") return false;

    auto saved_gc = load_grid(path);
    auto saved_ssc = load_space_scheme(path);

    if(saved_gc.dim!=gc.dim || saved_gc.N!=gc.N ||
       saved_gc.bbox!=gc.bbox || saved_gc.subdomains!=gc.subdomains)
    return false;

    const auto * saved = dynamic_cast<const anisotrop_laplace *>(saved_ssc.scheme.get());
    const auto * current = dynamic_cast<const anisotrop_laplace *>(ssc.scheme.get());
    if(!saved || !current || saved->k!=current->k) return false;

    for(int i=0; i<gc.subdomains.size(); i++)
    for(const string suffix : {"_ii", "_ib", "_bi", "_bb", "_gb", "_gi"})
    if(!fs::is_regular_file(path+"/"+to_string(i)+suffix)) return false;

    return true;
}



void space_matrix_assembler_io::import_matrixes(
    space_matrix_assembler & sma,
    string path
)
{
    const auto & interactions =
        sma.gp.get_subdomain_interactions();

    auto & systems = sma.subdomain_systems;

    systems.resize(interactions.size());

    for(int i=0; i<systems.size(); i++)
    {
        subdomain_system & ss = systems[i];

        string prefix = path+"/"+to_string(i);

        import_spmat(prefix+"_ii", ss.ii);
        import_spmat(prefix+"_ib", ss.ib);
        import_spmat(prefix+"_bi", ss.bi);
        import_spmat(prefix+"_bb", ss.bb);
        import_spmat(prefix+"_gb", ss.gb_subd);
        import_spmat(prefix+"_gi", ss.gi_subd);

        const subdomain_interaction & si = *interactions[i];

        check_matrix_size(ss.ii, si.get_ii());
        check_matrix_size(ss.ib, si.get_ib());
        check_matrix_size(ss.bi, si.get_bi());
        check_matrix_size(ss.bb, si.get_bb());
        check_matrix_size(ss.gb_subd, si.get_global_gb());
        check_matrix_size(ss.gi_subd, si.get_global_gi());
    }

    import_spmat(
        path+"/base_boundary_system",
        sma.base_boundary_system
    );

    const interaction & bi =
        sma.gp.get_base_boundary_interaction();

    for(const triplet & t : sma.base_boundary_system)
    if(t.row()<0 || t.row()>=bi.get_output_size() ||
       t.col()<0 || t.col()>=bi.get_input_size())
    throw simple_error("Invalid boundary triplet");
}



void space_matrix_assembler_io::export_matrixes(
    const space_matrix_assembler & sma,
    const grid_config & gc,
    string path
) const
{
    fs::create_directories(path);
    fs::remove(path+"/format");

    const auto & systems = sma.subdomain_systems;

    for(int i=0; i<systems.size(); i++)
    {
        const subdomain_system & ss = systems[i];

        string prefix = path+"/"+to_string(i);

        export_spmat(prefix+"_ii", ss.ii);
        export_spmat(prefix+"_ib", ss.ib);
        export_spmat(prefix+"_bi", ss.bi);
        export_spmat(prefix+"_bb", ss.bb);
        export_spmat(prefix+"_gb", ss.gb_subd);
        export_spmat(prefix+"_gi", ss.gi_subd);
    }

    export_spmat(
        path+"/base_boundary_system",
        sma.base_boundary_system
    );

    // Small configuration snapshots, not a saved geometry.
    write_grid(path, gc);
    write_space_scheme(path, sma.ssc);

    std::ofstream format(path+"/format.tmp");
    format<<"schurdd_spatial_v2\n";
    format.close();
    if(!format) throw simple_error("Cannot write spatial matrix format");
    fs::rename(path+"/format.tmp", path+"/format");
}
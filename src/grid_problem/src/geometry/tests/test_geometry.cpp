#include "cartesian_uniform.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>

void check(bool ok, const char * message)
{
    if(!ok) throw std::runtime_error(message);
}

struct reference_grid
{
    grid_config gc;
    vector<int> stride;
    int amount = 1;
    vector<int> owners;
    vector<vector<int>> inner, boundary, gb;

    reference_grid(const grid_config & config) : gc(config)
    {
        for(int n : gc.N)
        {
            stride.push_back(amount);
            amount *= n;
        }

        int P = gc.subdomains.size();
        owners.resize(amount, -1);
        inner.resize(P);
        boundary.resize(P);
        gb.resize(P);

        for(int i=0; i<amount; i++)
        {
            if(neighbors(i).size()!=2*gc.dim) continue;

            for(int s=0; s<P; s++)
            {
                bool inside = true;
                for(int d=0; d<gc.dim; d++)
                {
                    double h = (gc.bbox.second[d]-gc.bbox.first[d])/(gc.N[d]-1);
                    int lo = std::clamp(int(std::round((gc.subdomains[s].first[d]-gc.bbox.first[d])/h)), 1, gc.N[d]-1);
                    int hi = std::clamp(int(std::round((gc.subdomains[s].second[d]-gc.bbox.first[d])/h)), 1, gc.N[d]-1);
                    if(coord(i,d)<lo || coord(i,d)>=hi) inside = false;
                }
                if(inside)
                {
                    check(owners[i]==-1,"Reference overlap");
                    owners[i] = s;
                }
            }
            check(owners[i]!=-1,"Reference gap");
        }

        for(int i=0; i<amount; i++)
        {
            int s = owners[i];
            auto ns = neighbors(i);
            if(s==-1)
            {
                for(int p=0; p<P; p++)
                if(std::any_of(ns.begin(),ns.end(),[&](int n){return owners[n]==p;}))
                gb[p].push_back(i);
            }
            else
            {
                bool b = std::any_of(ns.begin(),ns.end(),[&](int n){return owners[n]!=-1 && owners[n]!=s;});
                (b ? boundary[s] : inner[s]).push_back(i);
            }
        }
    }

    int coord(int i,int d) const {return (i/stride[d])%gc.N[d];}

    point coordinates(int i) const
    {
        point p(gc.dim);
        for(int d=0; d<gc.dim; d++)
        p[d] = gc.bbox.first[d]+coord(i,d)*((gc.bbox.second[d]-gc.bbox.first[d])/(gc.N[d]-1));
        return p;
    }

    vector<int> neighbors(int i) const
    {
        vector<int> ns;
        for(int d=0; d<gc.dim; d++)
        if(coord(i,d)<gc.N[d]-1) ns.push_back(i+stride[d]);
        for(int d=0; d<gc.dim; d++)
        if(coord(i,d)>0) ns.push_back(i-stride[d]);
        return ns;
    }
};

void test_block(const reference_grid & ref, const interaction & block,
                const vector<int> & input, const vector<int> & output,
                bool cross_only = false)
{
    check(block.get_input_size()==input.size(),"Input size");
    check(block.get_output_size()==output.size(),"Output size");

    for(int i=0; i<input.size(); i++)
    check(block.get_input_coord(i)==ref.coordinates(input[i]),"Input coordinates");

    for(int i=0; i<output.size(); i++)
    {
        int out = output[i];
        auto row = block.get_vertex_interaction(i);
        check(row->get_output_coord()==ref.coordinates(out),"Row coordinates");
        check(block.get_output_coord(i)==ref.coordinates(out),"Output coordinates");
        vector<int> ns = ref.neighbors(out);
        ns.push_back(out);
        vector<point> coords;
        vector<int> indices, map;

        for(int j=0; j<ns.size(); j++)
        {
            coords.push_back(ref.coordinates(ns[j]));
            if(cross_only && (ref.owners[ns[j]]==-1 || ref.owners[ns[j]]==ref.owners[out])) continue;
            auto it = std::find(input.begin(),input.end(),ns[j]);
            if(it==input.end()) continue;
            indices.push_back(it-input.begin());
            map.push_back(j);
        }

        check(row->get_interacting_coords()==coords,"Full stencil coordinates");
        check(row->get_input_indexes()==indices,"Local column indices");
        check(row->get_input_coord_indexes()==map,"Column to coordinate mapping");
    }
}

void test_grid(const grid_config & gc)
{
    reference_grid ref(gc);
    cartesian_uniform grid(gc);
    const geometry & g = grid;
    const auto & sub = g.get_subdomain_interactions();
    check(sub.size()==gc.subdomains.size(),"Subdomain count");
    vector<int> all_boundary;

    for(int i=0; i<ref.amount; i++)
    {
        cartesian_vertex v(i,grid);
        check(v.get_subdomain()==ref.owners[i],"Vertex owner");
        check(v.get_coordinates()==ref.coordinates(i),"Vertex coordinates");
        check(v.get_neighbors()==ref.neighbors(i),"Vertex neighbors");
        check(v.is_global_boundary()==(ref.owners[i]==-1),"Global boundary predicate");
        int s=ref.owners[i];
        bool boundary=s!=-1 && std::binary_search(ref.boundary[s].begin(),ref.boundary[s].end(),i);
        check(v.is_subdomain_boundary()==boundary,"Interface predicate");
    }

    for(int s=0; s<sub.size(); s++)
    {
        const auto & si=*sub[s];
        const auto & a=ref.inner[s];
        const auto & b=ref.boundary[s];
        const auto & c=ref.gb[s];
        test_block(ref,si.get_ii(),a,a);
        test_block(ref,si.get_ib(),a,b);
        test_block(ref,si.get_bi(),b,a);
        test_block(ref,si.get_bb(),b,b);
        test_block(ref,si.get_global_gi(),c,a);
        test_block(ref,si.get_global_gb(),c,b);
        all_boundary.insert(all_boundary.end(),b.begin(),b.end());
    }

    test_block(ref,g.get_boundaries_interaction(),all_boundary,all_boundary,true);
}

grid_config regular(const voxel_point & N, const voxel_point & split)
{
    grid_config gc{};
    gc.dim=N.size();
    gc.N=N;
    gc.bbox={point(gc.dim,0),point(gc.dim,1)};
    int P=1;
    for(int x : split) P*=x;
    for(int i=0; i<P; i++)
    {
        int n=i;
        point a(gc.dim), b(gc.dim);
        for(int d=0; d<gc.dim; d++)
        {
            int j=n%split[d];
            n/=split[d];
            a[d]=double(j)/split[d];
            b[d]=double(j+1)/split[d];
        }
        gc.subdomains.push_back({a,b});
    }
    return gc;
}

void test_large()
{
    grid_config gc=regular({1000,1000,1000},{8,4,4});
    gc.try_to_import=true;
    cartesian_uniform grid(gc);
    const auto & si=grid.get_subdomain_interactions();
    check(si.size()==128,"Large grid subdomains");
    long long count=0, boundary=0;
    for(const auto & s : si)
    {
        count+=s->get_ii().get_output_size()+s->get_bb().get_output_size();
        boundary+=s->get_bb().get_output_size();
    }
    check(count==998LL*998*998,"Large grid coverage");
    check(boundary==grid.get_boundaries_interaction().get_output_size(),"Large grid interface");
    for(const auto & s : si)
    {
        const auto & block=s->get_global_gi();
        if(block.get_output_size())
        {
            auto row=block.get_vertex_interaction(block.get_output_size()-1);
            check(row->get_interacting_coords().size()==7,"Large grid stencil");
        }
    }
}

int main(int argc,char ** argv)
{
    if(argc>1 && string(argv[1])=="large")
    {
        test_large();
        cout<<"Large geometry OK"<<endl;
        return 0;
    }
    for(int threads : {1,4})
    {
        omp_set_num_threads(threads);
        test_grid(regular({3},{1}));
        test_grid(regular({6},{3}));
        test_grid(regular({11},{3}));
        test_grid(regular({6,7},{2,3}));
        test_grid(regular({8,9,7},{1,1,1}));
        test_grid(regular({8,9,7},{2,2,2}));
        test_grid(regular({6,6,6},{3,3,3}));
        test_grid(regular({5,6,5,4},{2,2,1,1}));
        grid_config t=regular({9,8,7},{2,1,1});
        t.subdomains.pop_back();
        t.subdomains.push_back({{.5,0,0},{1,.5,1}});
        t.subdomains.push_back({{.5,.5,0},{1,1,1}});
        test_grid(t);
        // Non-unit origin/steps and reversed subdomain order.
        std::reverse(t.subdomains.begin(),t.subdomains.end());
        for(auto & b : t.subdomains)
        for(int d=0;d<t.dim;d++)
        {
            b.first[d]=2*b.first[d]-1;
            b.second[d]=2*b.second[d]-1;
        }
        t.bbox={point(3,-1),point(3,1)};
        test_grid(t);

        auto invalid=regular({10,10},{2,1});
        invalid.subdomains[1]=invalid.subdomains[0];
        bool rejected=false;
        try {cartesian_uniform g(invalid);} catch(const simple_error &) {rejected=true;}
        check(rejected,"Overlap rejection");
        invalid=regular({10,10},{2,1});
        invalid.subdomains.pop_back();
        rejected=false;
        try {cartesian_uniform g(invalid);} catch(const simple_error &) {rejected=true;}
        check(rejected,"Gap rejection");
        invalid=regular({10,10},{2,1});
        invalid.subdomains[1].first=invalid.subdomains[1].second;
        rejected=false;
        try {cartesian_uniform g(invalid);} catch(const simple_error &) {rejected=true;}
        check(rejected,"Empty subdomain rejection");
        cout<<"Reference checks OK, threads="<<threads<<endl;
    }
    unique_ptr<vertex_interaction> saved;
    {
        cartesian_uniform g(regular({6,7,8},{1,1,1}));
        const auto & block=g.get_subdomain_interactions()[0]->get_global_gi();
        saved=block.get_vertex_interaction(0);
        check(saved->get_input_indexes().size()==3,"Interior node adjacent to three external faces");
        check(g.get_boundaries_interaction().get_output_size()==0,"One subdomain has no interface");
    }
    check(saved->get_interacting_coords().size()==7,"Row outlives geometry");
    check(saved->get_input_indexes().size()==3,"Saved row columns");
    test_large();
    cout<<"All geometry tests OK"<<endl;
}

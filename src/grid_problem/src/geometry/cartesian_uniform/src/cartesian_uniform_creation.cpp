#include "cartesian_uniform.h"
#include <algorithm>

int cartesian_uniform::find_subdomain(int i) const
{
    if(cartesian_vertex(i, *this).is_global_boundary()) return -1;

    for(int s=0; s<subdomains.size(); s++)
    if(box_contains(subdomains[s], i)) return s;

    return -1;
}



int cartesian_uniform::box_amount(const integer_bbox & box) const
{
    int size = 1;

    for(int d=0; d<gc.dim; d++)
    {
        int n = box.second[d]-box.first[d];
        if(n<=0) return 0;
        size *= n;
    }

    return size;
}



bool cartesian_uniform::box_contains(const integer_bbox & box, int i) const
{
    if(i<0 || i>=amount) return false;

    for(int d=0; d<gc.dim; d++)
    {
        int c = (i/csum[d])%gc.N[d];
        if(c<box.first[d] || c>=box.second[d]) return false;
    }

    return true;
}



// Number of nodes in box with global index strictly less than i.
// The highest axis is most significant (axis zero varies fastest).
int cartesian_uniform::box_rank(const integer_bbox & box, int i) const
{
    int size = box_amount(box);
    if(size==0 || i<=0) return 0;
    if(i>=amount) return size;

    int result = 0;

    for(int d=gc.dim-1; d>=0; d--)
    {
        int lo = box.first[d], hi = box.second[d];
        int c = (i/csum[d])%gc.N[d];
        size /= hi-lo;
        result += std::clamp(c-lo, 0, hi-lo)*size;
        if(c<lo || c>=hi) break;
    }

    return result;
}



int cartesian_uniform::box_index(const integer_bbox & box, int i) const
{
    if(i<0 || i>=box_amount(box)) throw simple_error("Invalid local index");

    int result = 0;

    for(int d=0; d<gc.dim; d++)
    {
        int n = box.second[d]-box.first[d];
        result += (box.first[d]+i%n)*csum[d];
        i /= n;
    }

    return result;
}



// Remove only the faces that adjoin a DIFFERENT subdomain. A face on
// the global boundary is not removed. Coverage is checked at creation.
cartesian_uniform::integer_bbox cartesian_uniform::inner_bbox(int s) const
{
    integer_bbox box = subdomains[s];

    for(int d=0; d<gc.dim; d++)
    {
        if(box.first[d]>1) box.first[d]++;
        if(box.second[d]<gc.N[d]-1) box.second[d]--;
    }

    return box;
}



// External Dirichlet nodes adjacent to a subdomain: one face per side.
// These faces are disjoint because only the face axis is on the boundary.
cartesian_uniform::integer_bbox cartesian_uniform::global_face_bbox(
    int s, int d, bool upper
) const
{
    integer_bbox box = subdomains[s];

    if(upper && box.second[d]==gc.N[d]-1)
    {
        box.first[d] = gc.N[d]-1;
        box.second[d] = gc.N[d];
    }
    else if(!upper && box.first[d]==1)
    {
        box.first[d] = 0;
        box.second[d] = 1;
    }
    else box.second[d] = box.first[d];

    return box;
}



int cartesian_uniform::group_rank(int s, node_group group, int i) const
{
    if(group==node_group::inner)
    return box_rank(inner_bbox(s), i);

    if(group==node_group::boundary)
    return box_rank(subdomains[s], i)-box_rank(inner_bbox(s), i);

    int result = 0;

    for(int d=0; d<gc.dim; d++)
    {
        result += box_rank(global_face_bbox(s, d, false), i);
        result += box_rank(global_face_bbox(s, d, true), i);
    }

    return result;
}



int cartesian_uniform::group_amount(int s, node_group group) const
{
    return group_rank(s, group, amount);
}



int cartesian_uniform::group_index(int s, node_group group, int i) const
{
    if(group==node_group::inner) return box_index(inner_bbox(s), i);

    if(i<0 || i>=group_amount(s, group)) throw simple_error("Invalid local index");

    // Select by rank, without iterating over nodes. Sorted global order
    // is preserved even where several faces intersect in index space.
    int lo = 0, hi = amount-1;

    while(lo<hi)
    {
        int mid = lo+(hi-lo)/2;
        if(group_rank(s, group, mid+1)>i) hi = mid;
        else lo = mid+1;
    }

    return lo;
}



int cartesian_uniform::find_group_index(int s, node_group group, int i) const
{
    if(i<0 || i>=amount) return -1;

    if(group==node_group::global_boundary)
    {
        if(!cartesian_vertex(i, *this).is_global_boundary()) return -1;

        int rank = group_rank(s, group, i);
        return group_rank(s, group, i+1)>rank ? rank : -1;
    }

    const integer_bbox & box = subdomains[s];
    if(!box_contains(box, i)) return -1;

    integer_bbox inner = inner_bbox(s);
    bool inside = box_contains(inner, i);

    if(group==node_group::inner)
    return inside ? box_rank(inner, i) : -1;

    return inside ? -1 : box_rank(box, i)-box_rank(inner, i);
}

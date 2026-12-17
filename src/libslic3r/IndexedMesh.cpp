#include "IndexedMesh.hpp"
#include "libslic3r/AABBTreeIndirect.hpp"
#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/libslic3r.h"

#include <Eigen/Core>
#include <Eigen/Geometry>
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace Slic3r {

class IndexedMesh::AABBImpl {
private:
    AABBTreeIndirect::Tree3f m_tree;
    double                   m_triangle_ray_epsilon;

public:
    void init(const indexed_triangle_set &its, bool calculate_epsilon)
    {
        m_triangle_ray_epsilon = 0.000001;
        if (calculate_epsilon) {
            // Calculate epsilon from average triangle edge length.
            double l = its_average_edge_length(its);
            if (l > 0)
                m_triangle_ray_epsilon = 0.000001 * l * l;
        }
        m_tree = AABBTreeIndirect::build_aabb_tree_over_indexed_triangle_set(
            its.vertices, its.indices);
    }

    void intersect_ray(const indexed_triangle_set &its,
                       const Vec3d                &s,
                       const Vec3d                &dir,
                       AABBTreeIndirect::Hit<float> &hit)
    {
        AABBTreeIndirect::intersect_ray_first_hit(its.vertices, its.indices,
                                                  m_tree, s, dir, hit, m_triangle_ray_epsilon);
    }

    void intersect_ray(const indexed_triangle_set &its,
                       const Vec3d                &s,
                       const Vec3d                &dir,
                       std::vector<AABBTreeIndirect::Hit<float>> &hits)
    {
        AABBTreeIndirect::intersect_ray_all_hits(its.vertices, its.indices,
                                                 m_tree, s, dir, hits, m_triangle_ray_epsilon);
    }

    double squared_distance(const indexed_triangle_set  &its,
                            const Vec3d                 &point,
                            int                         &i,
                            Eigen::Matrix<double, 1, 3> &closest)
    {
        size_t idx_unsigned{0};
        Vec3d  closest_vec3d{Vec3d::Zero()};
        const double dist{
            AABBTreeIndirect::squared_distance_to_indexed_triangle_set(
                its.vertices, its.indices, m_tree, point, idx_unsigned,
                closest_vec3d)};
        i       = int(idx_unsigned);
        closest = closest_vec3d;
        return dist;
    }
};

template<class M> void IndexedMesh::init(const M &mesh, bool calculate_epsilon)
{
    BoundingBoxf3 bb = bounding_box(mesh);
    m_ground_level += bb.min(Z);

    // Build the AABB acceleration tree
    m_aabb->init(*m_tm, calculate_epsilon);
}

IndexedMesh::IndexedMesh(const indexed_triangle_set &tmesh, bool calculate_epsilon)
    : m_tm(&tmesh), m_aabb(new AABBImpl())
{
    init(tmesh, calculate_epsilon);
}

IndexedMesh::IndexedMesh(const TriangleMesh &mesh, bool calculate_epsilon)
    : m_tm(&mesh.its), m_aabb(new AABBImpl())
{
    init(mesh, calculate_epsilon);
}

IndexedMesh::~IndexedMesh() {}

IndexedMesh::IndexedMesh(const IndexedMesh &other)
    : m_tm(other.m_tm), m_ground_level(other.m_ground_level), m_gnd_offset(other.m_gnd_offset),
      m_aabb(new AABBImpl(*other.m_aabb)) {}

IndexedMesh &IndexedMesh::operator=(const IndexedMesh &other)
{
    m_tm           = other.m_tm;
    m_ground_level = other.m_ground_level;
    m_gnd_offset   = other.m_gnd_offset;
    m_aabb.reset(new AABBImpl(*other.m_aabb));
    return *this;
}

IndexedMesh &IndexedMesh::operator=(IndexedMesh &&other) = default;

IndexedMesh::IndexedMesh(IndexedMesh &&other) = default;

const std::vector<Vec3f> &IndexedMesh::vertices() const
{
    return m_tm->vertices;
}

const std::vector<Vec3i32> &IndexedMesh::indices() const
{
    return m_tm->indices;
}

const Vec3f &IndexedMesh::vertices(size_t idx) const
{
    return m_tm->vertices[idx];
}

const Vec3i32 &IndexedMesh::indices(size_t idx) const
{
    return m_tm->indices[idx];
}

Vec3d IndexedMesh::normal_by_face_id(int face_id) const
{
    return its_unnormalized_normal(*m_tm, face_id).cast<double>().normalized();
}

IndexedMesh::hit_result IndexedMesh::query_ray_hit(const Vec3d &s, const Vec3d &dir) const
{
    assert(is_approx(dir.norm(), 1.));
    AABBTreeIndirect::Hit<float> hit{-1, -1, 0.f, 0.f, std::numeric_limits<float>::infinity()};

    m_aabb->intersect_ray(*m_tm, s, dir, hit);
    hit_result ret(*this);
    ret.m_t      = double(hit.t);
    ret.m_dir    = dir;
    ret.m_source = s;
    if (!std::isinf(hit.t) && !std::isnan(hit.t)) {
        ret.m_normal  = this->normal_by_face_id(hit.id);
        ret.m_face_id = hit.id;
    }

    return ret;
}

std::vector<IndexedMesh::hit_result> IndexedMesh::query_ray_hits(const Vec3d &s, const Vec3d &dir) const
{
    std::vector<IndexedMesh::hit_result>     outs;
    std::vector<AABBTreeIndirect::Hit<float>> hits;
    m_aabb->intersect_ray(*m_tm, s, dir, hits);

    // The sort is necessary, the hits are not always sorted.
    std::sort(hits.begin(), hits.end(),
              [](const AABBTreeIndirect::Hit<float> &a, const AABBTreeIndirect::Hit<float> &b) { return a.t < b.t; });

    outs.reserve(hits.size());
    for (const AABBTreeIndirect::Hit<float> &hit : hits) {
        outs.emplace_back(IndexedMesh::hit_result(*this));
        outs.back().m_t      = double(hit.t);
        outs.back().m_dir    = dir;
        outs.back().m_source = s;
        if (!std::isinf(hit.t) && !std::isnan(hit.t)) {
            outs.back().m_normal  = this->normal_by_face_id(hit.id);
            outs.back().m_face_id = hit.id;
        }
    }

    return outs;
}

double IndexedMesh::squared_distance(const Vec3d &p, int &i, Vec3d &c) const
{
    Eigen::Matrix<double, 1, 3> pp = p;
    Eigen::Matrix<double, 1, 3> cc;
    double sqdst = m_aabb->squared_distance(*m_tm, pp, i, cc);
    c = cc;
    return sqdst;
}

} // namespace Slic3r

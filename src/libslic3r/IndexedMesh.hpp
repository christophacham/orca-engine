#ifndef SLIC3R_INDEXEDMESH_HPP
#define SLIC3R_INDEXEDMESH_HPP

#include <cassert>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <vector>

#include <libslic3r/Point.hpp>

struct indexed_triangle_set;

namespace Slic3r {

class TriangleMesh;

class IndexedMesh {
    class AABBImpl;

    const indexed_triangle_set *m_tm;
    double m_ground_level = 0, m_gnd_offset = 0;

    std::unique_ptr<AABBImpl> m_aabb;

    template<class M> void init(const M &mesh, bool calculate_epsilon);

public:
    // calculate_epsilon ... calculate epsilon for triangle-ray intersection from an average triangle edge length.
    // If set to false, a default epsilon is used, which works for "reasonable" meshes.
    explicit IndexedMesh(const indexed_triangle_set &tmesh, bool calculate_epsilon = false);
    explicit IndexedMesh(const TriangleMesh &mesh, bool calculate_epsilon = false);

    IndexedMesh(const IndexedMesh &other);
    IndexedMesh &operator=(const IndexedMesh &other);

    IndexedMesh(IndexedMesh &&other);
    IndexedMesh &operator=(IndexedMesh &&other);

    ~IndexedMesh();

    inline double ground_level() const { return m_ground_level + m_gnd_offset; }
    inline void   ground_level_offset(double o) { m_gnd_offset = o; }
    inline double ground_level_offset() const { return m_gnd_offset; }

    const std::vector<Vec3f>   &vertices() const;
    const std::vector<Vec3i32> &indices() const;
    const Vec3f                &vertices(size_t idx) const;
    const Vec3i32              &indices(size_t idx) const;

    // Result of a raycast
    class hit_result {
        // m_t holds a distance from m_source to the intersection.
        double             m_t       = infty();
        int                m_face_id = -1;
        const IndexedMesh *m_mesh    = nullptr;
        Vec3d              m_dir;
        Vec3d              m_source;
        Vec3d              m_normal;
        friend class IndexedMesh;

        // A valid object of this class can only be obtained from
        // IndexedMesh::query_ray_hit method.
        explicit inline hit_result(const IndexedMesh &em) : m_mesh(&em) {}

    public:
        // This denotes no hit on the mesh.
        static inline constexpr double infty() { return std::numeric_limits<double>::infinity(); }

        explicit inline hit_result(double val = infty()) : m_t(val) {}

        inline double       distance() const { return m_t; }
        inline const Vec3d &direction() const { return m_dir; }
        inline const Vec3d &source() const { return m_source; }
        inline Vec3d        position() const { return m_source + m_dir * m_t; }
        inline int          face() const { return m_face_id; }
        inline bool         is_valid() const { return m_mesh != nullptr; }
        inline bool         is_hit() const { return m_face_id >= 0 && !std::isinf(m_t); }

        inline const Vec3d &normal() const
        {
            assert(is_valid());
            return m_normal;
        }

        inline bool is_inside() const
        {
            return is_hit() && normal().dot(m_dir) > 0;
        }
    };

    // Casting a ray on the mesh, returns the distance where the hit occurs.
    hit_result query_ray_hit(const Vec3d &s, const Vec3d &dir) const;

    // Casts a ray on the mesh and returns all hits
    std::vector<hit_result> query_ray_hits(const Vec3d &s, const Vec3d &dir) const;

    double squared_distance(const Vec3d &p, int &i, Vec3d &c) const;
    inline double squared_distance(const Vec3d &p) const
    {
        int   i;
        Vec3d c;
        return squared_distance(p, i, c);
    }

    Vec3d normal_by_face_id(int face_id) const;

    const indexed_triangle_set *get_triangle_mesh() const { return m_tm; }
};

} // namespace Slic3r

#endif // SLIC3R_INDEXEDMESH_HPP

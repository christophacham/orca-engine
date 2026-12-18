#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <fstream>
#include "libslic3r/Point.hpp"
#include "libslic3r/libslic3r.h"
#include <limits>
#include <random>
#include <ratio>
#include <catch2/catch_all.hpp>
#include <vector>
#include <string>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/generators/catch_generators.hpp>
#include "libslic3r/Geometry.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include <Eigen/Core>

#include "test_utils.hpp"

using namespace Slic3r;
using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

TEST_CASE("Split empty mesh", "[its_split][its]") {

    indexed_triangle_set its;

    std::vector<indexed_triangle_set> res = its_split(its);

    REQUIRE(res.empty());
}

TEST_CASE("Split simple mesh consisting of one part", "[its_split][its]") {

    auto cube = its_make_cube(10., 10., 10.);

    std::vector<indexed_triangle_set> res = its_split(cube);

    REQUIRE(res.size() == 1);
    REQUIRE(res.front().indices.size() == cube.indices.size());
    REQUIRE(res.front().vertices.size() == cube.vertices.size());
}

// Dump each split part as its own OBJ for eyeballing; no-op in release.
void debug_write_obj(const std::vector<indexed_triangle_set> &res, const std::string &name)
{
#ifndef NDEBUG
    size_t part_idx = 0;
    for (const auto &part_its : res)
        write_debug_obj("indexed_triangle_set/" + name + std::to_string(part_idx++) + ".obj", part_its);
#else
    (void) res; (void) name;
#endif
}

TEST_CASE("Split two non-watertight mesh", "[its_split][its]") {

    auto cube1 = its_make_cube(10., 10., 10.);
    cube1.indices.pop_back();
    auto cube2 = cube1;

    its_transform(cube1, identity3f().translate(Vec3f{-5.f, 0.f, 0.f}));
    its_transform(cube2, identity3f().translate(Vec3f{5.f, 0.f, 0.f}));

    its_merge(cube1, cube2);

    std::vector<indexed_triangle_set> res = its_split(cube1);

    REQUIRE(res.size() == 2);
    REQUIRE(res[0].indices.size() == res[1].indices.size());
    REQUIRE(res[0].indices.size() == cube2.indices.size());
    REQUIRE(res[0].vertices.size() == res[1].vertices.size());
    REQUIRE(res[0].vertices.size() == cube2.vertices.size());

    debug_write_obj(res, "parts_non_watertight");
}

TEST_CASE("Split non-manifold mesh", "[its_split][its]") {

    auto cube = its_make_cube(10., 10., 10.), cube_low = cube;

    its_transform(cube_low, identity3f().translate(Vec3f{10.f, 10.f, 10.f}));
    its_merge(cube, cube_low);
    its_merge_vertices(cube);

    std::vector<indexed_triangle_set> res = its_split(cube);

    REQUIRE(res.size() == 2);
    REQUIRE(res[0].indices.size() == res[1].indices.size());
    REQUIRE(res[0].indices.size() == cube_low.indices.size());
    REQUIRE(res[0].vertices.size() == res[1].vertices.size());
    REQUIRE(res[0].vertices.size() == cube_low.vertices.size());

    debug_write_obj(res, "cubes_non_manifold");
}

TEST_CASE("Split two watertight meshes", "[its_split][its]") {

    auto sphere1 = its_make_sphere(10., 2 * PI / 200.), sphere2 = sphere1;

    its_transform(sphere1, identity3f().translate(Vec3f{-5.f, 0.f, 0.f}));
    its_transform(sphere2, identity3f().translate(Vec3f{5.f, 0.f, 0.f}));

    its_merge(sphere1, sphere2);

    std::vector<indexed_triangle_set> res = its_split(sphere1);

    REQUIRE(res.size() == 2);
    REQUIRE(res[0].indices.size() == res[1].indices.size());
    REQUIRE(res[0].indices.size() == sphere2.indices.size());
    REQUIRE(res[0].vertices.size() == res[1].vertices.size());
    REQUIRE(res[0].vertices.size() == sphere2.vertices.size());

    debug_write_obj(res, "parts_watertight");
}

TEST_CASE("Faces sharing one edge pair up in face order", "[its]")
{
    // All five faces share the edge between vertices 0 and 1: faces 0, 1 and 4 run along it from 0 to 1, faces 2 and 3
    // from 1 to 0. In face order, each face takes the first later face of the other direction that is still free, so
    // 0 pairs with 2, 1 with 3, and the edge of 4 stays open, as do all the other edges.
    indexed_triangle_set its;
    its.vertices = {{0.f, 0.f, 0.f}, {1.f, 0.f, 0.f}, {0.f, 1.f, 0.f}, {0.f, -1.f, 0.f},
                    {0.f, 0.f, 1.f}, {0.f, 0.f, -1.f}, {0.f, 1.f, 1.f}};
    its.indices  = {{0, 1, 2}, {0, 1, 3}, {1, 0, 4}, {1, 0, 5}, {0, 1, 6}};
    const std::vector<Vec3i32> expected = {{2, -1, -1}, {3, -1, -1}, {0, -1, -1}, {1, -1, -1}, {-1, -1, -1}};

    CHECK(its_face_neighbors(its) == expected);
    CHECK(its_face_neighbors_par(its) == expected);
}

TEST_CASE("Parallel face neighbors match the sequential ones where many faces share an edge", "[its]")
{
    // Every spine edge is shared by six pages of both directions, with the spine on each of the three edges of a face.
    // The pages of a spine lie far apart in the face list, so different threads reach them, and which pages pair up
    // must not depend on which thread gets there first.
    constexpr int spines = 2000;
    constexpr int pages  = 6;
    indexed_triangle_set its;
    for (int spine = 0; spine < spines; ++spine) {
        its.vertices.emplace_back(float(spine), 0.f, 0.f);
        its.vertices.emplace_back(float(spine), 1.f, 0.f);
    }
    for (int page = 0; page < pages; ++page)
        for (int spine = 0; spine < spines; ++spine) {
            const int  apex    = int(its.vertices.size());
            const bool forward = (page + spine) % 3 != 0;
            const int  from    = forward ? 2 * spine : 2 * spine + 1;
            const int  to      = forward ? 2 * spine + 1 : 2 * spine;
            its.vertices.emplace_back(float(spine), 0.5f, float(page + 1));
            its.indices.emplace_back(page % 3 == 0 ? stl_triangle_vertex_indices(from, to, apex) :
                                     page % 3 == 1 ? stl_triangle_vertex_indices(apex, from, to) :
                                                     stl_triangle_vertex_indices(to, apex, from));
        }

    const std::vector<Vec3i32> sequential = its_face_neighbors(its);
    // Each spine has four pages of one direction and two of the other, so two pairs.
    REQUIRE(std::count_if(sequential.begin(), sequential.end(), [](const Vec3i32 &n) { return n.maxCoeff() >= 0; }) ==
            4 * spines);
    CHECK(its_face_neighbors_par(its) == sequential);
}

TEST_CASE("A box far from the origin has its center of mass at its center and spreads as a box", "[its]")
{
    indexed_triangle_set box = its_make_cube(10., 20., 30.);
    for (Vec3f &v : box.vertices)
        v += Vec3f(1000.f, 2000.f, 300.f);
    const MassProperties solid = its_mass_properties(box);
    CHECK_THAT(solid.volume, WithinRel(10. * 20. * 30., 1e-6));
    CHECK_THAT(solid.mass, WithinRel(solid.volume, 1e-12));
    CHECK_THAT(solid.center.x(), WithinAbs(1005., 1e-6));
    CHECK_THAT(solid.center.y(), WithinAbs(2010., 1e-6));
    CHECK_THAT(solid.center.z(), WithinAbs(315., 1e-6));
    // A box of side a spreads a^2 / 12 along it.
    const Matrix3d spread = Vec3d(100., 400., 900.).asDiagonal() * (1. / 12.);
    CHECK_THAT((solid.spread - spread).norm(), WithinAbs(0., 1e-6));
}

TEST_CASE("The center of mass of a cone lies a quarter of its height above the base", "[its]")
{
    // Neither the surface centroid nor the vertex average lands there.
    const double         h     = 40.;
    const MassProperties solid = its_mass_properties(its_make_cone(10., h));
    CHECK(solid.volume > 0.);
    CHECK_THAT(solid.center.z(), WithinAbs(h / 4., 1e-4));
    CHECK_THAT(solid.center.x(), WithinAbs(0., 1e-4));
    CHECK_THAT(solid.center.y(), WithinAbs(0., 1e-4));
    // 3 h^2 / 80 along the axis.
    CHECK_THAT(solid.spread(2, 2), WithinRel(3. * h * h / 80., 1e-4));
}

TEST_CASE("A cavity moves the center of mass away from it", "[its]")
{
    indexed_triangle_set solid  = its_make_cube(20., 20., 20.);
    indexed_triangle_set cavity = its_make_cube(10., 10., 8.);
    for (Vec3f &v : cavity.vertices)
        v += Vec3f(5.f, 5.f, 10.f);
    its_flip_triangles(cavity);
    its_merge(solid, cavity);
    const MassProperties hollow = its_mass_properties(solid);
    // A 20 mm cube centered at z 10 less a 10x10x8 mm cavity centered at z 14.
    CHECK_THAT(hollow.volume, WithinRel(8000. - 800., 1e-6));
    CHECK_THAT(hollow.center.x(), WithinAbs(10., 1e-6));
    CHECK_THAT(hollow.center.y(), WithinAbs(10., 1e-6));
    CHECK_THAT(hollow.center.z(), WithinAbs((8000. * 10. - 800. * 14.) / (8000. - 800.), 1e-6));
}

TEST_CASE("The mass properties follow an affine transformation of the mesh", "[its]")
{
    indexed_triangle_set cone  = its_make_cone(10., 40.);
    const MassProperties solid = its_mass_properties(cone);
    const Transform3d trafo = Geometry::translation_transform({ 50., -20., 7. }) * Geometry::rotation_transform({ 0.3, -0.5, 1.2 }) *
                              Geometry::scale_transform({ 2., 0.5, 1.5 });
    for (Vec3f &v : cone.vertices)
        v = (trafo * v.cast<double>()).cast<float>();
    const MassProperties moved    = its_mass_properties(cone);
    const MassProperties expected = solid.transformed(trafo);
    CHECK_THAT(moved.volume, WithinRel(expected.volume, 1e-5));
    CHECK_THAT(moved.mass, WithinRel(expected.mass, 1e-5));
    CHECK_THAT((moved.center - expected.center).norm(), WithinAbs(0., 1e-4));
    CHECK_THAT((moved.spread - expected.spread).norm(), WithinAbs(0., 1e-3));
}

TEST_CASE("Flipped faces keep the mass properties", "[its]")
{
    indexed_triangle_set cone  = its_make_cone(10., 40.);
    const MassProperties solid = its_mass_properties(cone);
    its_flip_triangles(cone);
    const MassProperties flipped = its_mass_properties(cone);
    CHECK_THAT(flipped.volume, WithinRel(solid.volume, 1e-9));
    CHECK_THAT((flipped.center - solid.center).norm(), WithinAbs(0., 1e-9));
    CHECK_THAT((flipped.spread - solid.spread).norm(), WithinAbs(0., 1e-9));
}

static std::vector<Vec3f> reference_corner_normals(const indexed_triangle_set &its, double threshold_degrees)
{
    const size_t       num_faces = its.indices.size();
    std::vector<Vec3f> normals(3 * num_faces, Vec3f::Zero());
    std::vector<Vec3d> area_normals(num_faces, Vec3d::Zero());
    std::vector<Vec3d> unit_normals(num_faces, Vec3d::Zero());
    std::vector<char>  valid(num_faces, 0);
    std::vector<std::vector<size_t>> vf(its.vertices.size());

    for (size_t f = 0; f < num_faces; ++f) {
        const stl_triangle_vertex_indices &face = its.indices[f];
        const Vec3d v0 = its.vertices[face[0]].cast<double>();
        const Vec3d n  = (its.vertices[face[1]].cast<double>() - v0).cross(its.vertices[face[2]].cast<double>() - v0);
        const double len2 = n.squaredNorm();
        if (len2 > 0. && std::isfinite(len2)) {
            area_normals[f] = n;
            unit_normals[f] = n / std::sqrt(len2);
            valid[f]        = 1;
        }
        for (int c = 0; c < 3; ++c)
            vf[size_t(face[c])].push_back(f);
    }

    const double cos_threshold = std::cos(threshold_degrees * PI / 180.);
    for (size_t f = 0; f < num_faces; ++f) {
        if (!valid[f])
            continue;
        for (int c = 0; c < 3; ++c) {
            Vec3d sum = Vec3d::Zero();
            for (size_t g : vf[size_t(its.indices[f][c])])
                if (valid[g] && unit_normals[f].dot(unit_normals[g]) > cos_threshold)
                    sum += area_normals[g];
            if (const double len2 = sum.squaredNorm(); len2 > 0. && std::isfinite(len2))
                normals[3 * f + c] = (sum / std::sqrt(len2)).cast<float>();
        }
    }
    return normals;
}

static indexed_triangle_set rim_fanned_cylinder(int sides)
{
    indexed_triangle_set its;
    for (int z = 0; z < 2; ++z)
        for (int i = 0; i < sides; ++i) {
            const double angle = 2. * PI * i / sides;
            its.vertices.emplace_back(float(10. * std::cos(angle)), float(10. * std::sin(angle)), float(20 * z));
        }
    for (int i = 1; i + 1 < sides; ++i) {
        its.indices.emplace_back(0, i + 1, i);
        its.indices.emplace_back(sides, sides + i, sides + i + 1);
    }
    for (int i = 0; i < sides; ++i) {
        const int next = (i + 1) % sides;
        its.indices.emplace_back(i, next, sides + next);
        its.indices.emplace_back(i, sides + next, sides + i);
    }
    return its;
}

// A triangle fan around an apex raised apex_height above its rim, plus one degenerate face.
static indexed_triangle_set fan_with_degenerate_face(int segments, double radius, const Vec3d &center, double apex_height)
{
    indexed_triangle_set its;
    its.vertices.emplace_back((center + apex_height * Vec3d::UnitZ()).cast<float>());
    for (int i = 0; i < segments; ++i) {
        const double angle = 2. * PI * i / segments;
        its.vertices.emplace_back((center + radius * Vec3d(std::cos(angle), std::sin(angle), 0.)).cast<float>());
    }
    for (int i = 0; i < segments; ++i)
        its.indices.emplace_back(0, 1 + i, 1 + (i + 1) % segments);
    its.indices.emplace_back(1, 1, 2);
    return its;
}

static indexed_triangle_set with_nan_vertex(indexed_triangle_set its, size_t vertex_id)
{
    its.vertices[vertex_id].x() = std::numeric_limits<float>::quiet_NaN();
    return its;
}

// A flat fan plus one small face at its apex for each direction on a 1 degree grid, except 3 to 7 degrees from the
// fan, where faces would sit near the 5 degree threshold. The small faces come first.
static indexed_triangle_set fan_with_scattered_faces(int segments, int grid)
{
    indexed_triangle_set its       = fan_with_degenerate_face(segments, 10., Vec3d::Zero(), 0.);
    const size_t         fan_faces = its.indices.size();
    for (int a = 0; a < grid; ++a)
        for (int b = 0; b < grid; ++b) {
            const Vec3d  normal = Vec3d(std::tan((a - grid / 2) * PI / 180.), std::tan((b - grid / 2) * PI / 180.), 1.).normalized();
            const double tilt   = std::acos(std::clamp(normal.z(), -1., 1.)) * 180. / PI;
            if (tilt > 3. && tilt < 7.)
                continue;
            const Vec3d side = normal.unitOrthogonal();
            its.vertices.emplace_back(side.cast<float>());
            its.vertices.emplace_back(normal.cross(side).cast<float>());
            its.indices.emplace_back(0, int(its.vertices.size()) - 2, int(its.vertices.size()) - 1);
        }
    std::rotate(its.indices.begin(), its.indices.begin() + fan_faces, its.indices.end());
    return its;
}

// How many times longer smoothing takes than computing the face normals of the same mesh, best of 3 runs each.
static double smoothing_time_ratio(const indexed_triangle_set &its)
{
    const auto best_ms = [](const auto &run) {
        double best = std::numeric_limits<double>::max();
        for (int i = 0; i < 3; ++i) {
            const auto started = std::chrono::steady_clock::now();
            run();
            best = std::min(best, std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count());
        }
        return best;
    };
    const double face_normals_ms = best_ms([&its] { REQUIRE(its_face_normals(its).size() == its.indices.size()); });
    const double smoothing_ms    = best_ms([&its] { REQUIRE(its_smooth_corner_normals(its, 5.).size() == 3 * its.indices.size()); });
    return smoothing_ms / face_normals_ms;
}

TEST_CASE("Smooth corner normals match pairwise reference per-corner normals", "[its]")
{
    // The raised fan's faces differ by up to 5 degrees around its apex, at the smoothing threshold.
    const indexed_triangle_set its =
        GENERATE(its_make_sphere(10., PI / 90.), its_make_sphere(10., PI / 12.), its_make_cylinder(10., 20., PI / 180.),
                 rim_fanned_cylinder(180), fan_with_degenerate_face(400, 10., Vec3d::Zero(), 0.),
                 fan_with_degenerate_face(400, 10., Vec3d(150., 150., 0.), 0.),
                 fan_with_degenerate_face(360, 10., Vec3d::Zero(), 10. * std::tan(2.5 * PI / 180.)),
                 with_nan_vertex(fan_with_degenerate_face(400, 10., Vec3d::Zero(), 0.5), 5), its_make_cube(10., 20., 30.));
    const std::vector<Vec3f> expected = reference_corner_normals(its, 5.);
    const std::vector<Vec3f> normals  = its_smooth_corner_normals(its, 5.);
    REQUIRE(normals.size() == expected.size());
    float  max_deviation = 0.f;
    size_t non_finite    = 0;
    for (size_t corner = 0; corner < normals.size(); ++corner) {
        non_finite += !normals[corner].allFinite();
        max_deviation = std::max(max_deviation, (normals[corner] - expected[corner]).norm());
    }
    CHECK(non_finite == 0);
    CHECK_THAT(max_deviation, WithinAbs(0., 1e-5));
}

TEST_CASE("Smooth corner normals are zero for a mesh with an index outside its vertices", "[its]")
{
    indexed_triangle_set its = fan_with_degenerate_face(10, 10., Vec3d::Zero(), 1.);
    its.indices.emplace_back(0, 1, int(its.vertices.size()));
    for (const Vec3f &normal : its_smooth_corner_normals(its, 5.))
        CHECK_THAT(normal.norm(), WithinAbs(0., 0.));
}

TEST_CASE("Smoothing a large tilted flat fan far from the origin costs a small multiple of its face normals", "[its]")
{
    // Tilted, so rounding its vertices to float scatters the face normals.
    indexed_triangle_set its = fan_with_degenerate_face(30000, 50., Vec3d::Zero(), 0.);
    its_transform(its, Geometry::translation_transform({150., 150., 100.}) * Geometry::rotation_transform({0.5, 0.3, 0.}));
    const double ratio = smoothing_time_ratio(its);
    // Comparing every pair of faces around the apex takes thousands of times longer.
    CHECK(ratio < 100.);
}

TEST_CASE("Smoothing a vertex shared by one large flat group and thousands of small ones costs a small multiple of its face normals", "[its]")
{
    const double ratio = smoothing_time_ratio(fan_with_scattered_faces(1000000, 80));
    // Scanning every face once per group, or every group for each face, takes hundreds of times longer.
    CHECK(ratio < 100.);
}

TEST_CASE("A torus has its own segment counts around the ring and around the tube", "[its]")
{
    const double               r     = 20.;
    const double               h     = 2.;
    const indexed_triangle_set torus = its_make_torus(r, h, 0.05, 0.3);
    // ceil(2 pi / 0.05) = 126 segments around the ring, ceil(2 pi / 0.3) = 21 around the tube.
    CHECK(torus.vertices.size() == 126 * 21);
    CHECK(torus.indices.size() == 2 * 126 * 21);
    // The true torus holds 2 pi^2 r h^2; 21 segments around the tube lose about 1.5 % of it.
    CHECK_THAT(its_mass_properties(torus).volume, WithinRel(2. * PI * PI * r * h * h, 0.02));
}

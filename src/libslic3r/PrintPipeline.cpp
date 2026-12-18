#ifdef _WIN32
// Keep this first. A header below reaches boost/regex, whose w32_regex_traits
// needs the Win32 types declared already.
#include <Windows.h>
#endif

#include "PrintBase.hpp"
#include <utility>
#include <string>
#include <mutex>
#include <vector>
#include "libslic3r.h"
#include "calib.hpp"
#include <cassert>
#include "CustomGCode.hpp"
#include "ObjectID.hpp"
#include <cstddef>
#include "Point.hpp"
#include "Polygon.hpp"
#include "Geometry.hpp"
#include <map>
#include <cmath>
#include <Eigen/Geometry>
#include <set>
#include "Slicing.hpp"
#include <cstdlib>
#include "TriangleSelector.hpp"
#include "GCode/AdaptivePAProcessor.hpp"
#include <exception>
#include <ostream>
#include "ExPolygon.hpp"
#include "Layer.hpp"
#include "FilamentGroup.hpp"
#include <memory>
#include "FilamentGroupUtils.hpp"
#include "MultiNozzleUtils.hpp"
#include <chrono>
#include <optional>
#include "GCode/GCodeProcessor.hpp"
#include "ThumbnailData.hpp"
#include "ExtrusionEntity.hpp"
#include <math.h>
#include "CommonDefs.hpp"
#include <ios>
#include <iomanip>
#include <tuple>
#include "Surface.hpp"
#include "Circle.hpp"
#include "Polyline.hpp"
#include "ArcFitter.hpp"
#include <cstdio>
#include <boost/filesystem/operations.hpp>
#include <boost/thread/lock_types.hpp>
#include <iterator>
#include "TriangleMesh.hpp"
#include "Config.hpp"
#include "Exception.hpp"
#include "IMEXHelpers.hpp"
#include "IMEXZones.hpp"
#include "Print.hpp"
#include "BoundingBox.hpp"
#include "Brim.hpp"
#include "ClipperUtils.hpp"
#include "ExclusionVolumeGeometry.hpp"
#include "Extruder.hpp"
#include "FilamentMixer.hpp"
#include "Flow.hpp"
#include "Geometry/ConvexHull.hpp"
#include "I18N.hpp"
#include "LifecycleEvents.hpp"
#include "ParallelForFirstError.hpp"
#include "ShortestPath.hpp"
#include "Thread.hpp"
#include "Time.hpp"
#include "GCode.hpp"
#include "BeltGCode.hpp"
#include "BeltTransform.hpp"
#include "GCode/WipeTower.hpp"
#include "GCode/WipeTower2.hpp"
#include "GCode/WipeTowerEstimate.hpp"
#include "Utils.hpp"
#include "PrintConfig.hpp"
#include "MaterialType.hpp"
#include "Model.hpp"
#include "format.hpp"
#include "LocalesUtils.hpp"
#include <float.h>

#include <algorithm>
#include <limits>
#include <numeric>
#include <optional>
#include <unordered_map>
#include <unordered_set>
#include <sstream>
#include <boost/filesystem/path.hpp>
#include <boost/format.hpp>
#include <boost/log/trivial.hpp>
#include <boost/regex.hpp>
#include <boost/nowide/fstream.hpp>

#include <tbb/blocked_range.h>
#include <tbb/parallel_for.h>

//BBS: add json support
#include "nlohmann/json.hpp"

#include "GCode/ConflictChecker.hpp"

#include <codecvt>
#include "PlaceholderParser.hpp"
#include "SurfaceCollection.hpp"
#include "BeltBrim.hpp"

namespace fs = boost::filesystem;

using namespace nlohmann;

// Mark string for localization and translate.
#define L(s) Slic3r::I18N::translate(s)

namespace Slic3r {

Print::Print() = default;
Print::~Print() { this->clear(); }

static std::vector<BedExcludeRegion> translated_bed_exclusion_volumes(const Print &print)
{
    std::vector<BedExcludeRegion> regions = get_bed_excluded_regions(print.config());
    const Point print_origin(scale_(print.get_plate_origin().x()), scale_(print.get_plate_origin().y()));

    for (BedExcludeRegion &region : regions)
        region.polygon.translate(print_origin);

    return regions;
}

static std::vector<std::vector<BedExcludeRegion>> translated_bed_exclusion_volumes_by_extruder(const Print &print)
{
    std::vector<std::vector<BedExcludeRegion>> regions_by_extruder = get_bed_excluded_regions_by_extruder(print.config());
    const Point print_origin(scale_(print.get_plate_origin().x()), scale_(print.get_plate_origin().y()));
    for (std::vector<BedExcludeRegion> &regions : regions_by_extruder)
        for (BedExcludeRegion &region : regions)
            region.polygon.translate(print_origin);
    return regions_by_extruder;
}

struct BedExclusionCollision
{
    size_t extruder_id;
    bool   collision_volume;
};

static bool intersects_bed_exclusion_purpose(
    const ModelInstance &instance,
    const std::vector<BedExcludeRegion> &regions,
    const bool collision_volume)
{
    return std::any_of(regions.begin(), regions.end(), [&](const BedExcludeRegion &region) {
        return region.is_collision_volume() == collision_volume &&
               instance.intersects_bed_exclude_region(region);
    });
}

static std::optional<BedExclusionCollision> colliding_bed_exclusion(
    const Print &print,
    const PrintObject &print_object,
    const ModelInstance &instance,
    const std::vector<std::vector<BedExcludeRegion>> &regions_by_extruder)
{
    if (regions_by_extruder.empty())
        return std::nullopt;

    // The legacy area is shared by every nozzle. Report it with Orca's
    // established wording even when opt-in collision volumes coexist.
    if (intersects_bed_exclusion_purpose(instance, regions_by_extruder.front(), false))
        return BedExclusionCollision{ 0, false };

    const bool automatic = is_auto_filament_map_mode(print.get_filament_map_mode());
    if (automatic && print.is_BBL_printer()) {
        // Bambu automatic grouping owns the concrete filament assignment and
        // the config starts with a non-authoritative [1, 1, ...] seed. Its
        // geometric-unprintable input steers individual filaments away from
        // colliding nozzles; validation only blocks an object when no nozzle
        // can print it.
        std::optional<size_t> first_collision;
        for (size_t extruder_id = 0; extruder_id < regions_by_extruder.size(); ++extruder_id) {
            if (!intersects_bed_exclusion_purpose(instance, regions_by_extruder[extruder_id], true))
                return std::nullopt;
            if (!first_collision.has_value())
                first_collision = extruder_id;
        }
        return first_collision.has_value() ?
            std::optional<BedExclusionCollision>(BedExclusionCollision{ *first_collision, true }) : std::nullopt;
    }

    // A mixed filament prints with its component filaments.
    const std::vector<unsigned int> filament_ids = expand_mixed_filaments(print_object.printing_extruders(),
        print.config().filament_is_mixed.values, print.config().filament_mixed_components.values);
    for (const unsigned int filament_id : filament_ids) {
        const int resolved_extruder = bed_exclusion_extruder_for_filament(
            filament_id, print.get_filament_maps(), print.get_filament_map_mode(), print.is_BBL_printer(),
            true, regions_by_extruder.size());
        if (resolved_extruder < 0)
            continue;
        const size_t extruder_id = size_t(resolved_extruder);
        if (intersects_bed_exclusion_purpose(instance, regions_by_extruder[extruder_id], true))
            return BedExclusionCollision{ extruder_id, true };
    }
    return std::nullopt;
}

static Polygons full_height_bed_exclusion_polygons(const std::vector<BedExcludeRegion> &regions)
{
    Polygons out;
    for (const BedExcludeRegion &region : regions)
        if (! region.has_z_range)
            out.emplace_back(region.polygon);
    return out;
}

StringObjectException Print::sequential_print_clearance_valid(const Print &print, Polygons *polygons, std::vector<std::pair<Polygon, float>>* height_polygons, StringObjectException *warning)
{
    StringObjectException single_object_exception;
    const auto& print_config = print.config();
    const Vec3d print_origin = print.get_plate_origin();
    const std::vector<std::vector<BedExcludeRegion>> exclusion_volumes = translated_bed_exclusion_volumes_by_extruder(print);

    struct print_instance_info
    {
        const PrintInstance *print_instance;
        BoundingBox    bounding_box;
        Polygon        hull_polygon;
        // Place of the instance in print.model()'s object and instance lists. Copies of one object get
        // one PrintObject per distinct transformation, so print.objects() does not list them in order.
        std::pair<int, int>  model_position;
        double               height; // top above the bed, raft included (PrintObject::print_z_max)
        float          object_skirt_offset;
        // Whether the instance reaches above extruder_clearance_height_to_rod, and the Y extent of it
        // the rod can hit while a later instance prints (see above_rod_y_range).
        bool                 has_above_rod = false;
        coord_t              rod_min_y     = 0;
        coord_t              rod_max_y     = 0;
    };
    // ORCA: Y extent of an instance's geometry above the rod height, in the same coordinates as the
    // bounding boxes below. Conservative: any triangle with a vertex above the rod contributes all
    // three of its vertices. Modifiers, blockers and negative volumes are not printed and are skipped.
    const double rod_height = print.config().extruder_clearance_height_to_rod.value;
    // A skirt is a wall around the whole footprint: a draft shield as tall as the object, otherwise
    // skirt_height layers tall. Once it can reach the rod, the rod can hit the whole footprint, not just
    // the geometry above the rod. A max_layer_height of 0 means 0.75 x nozzle diameter, as in Slicing.cpp.
    double max_layer_height = 0.;
    for (size_t i = 0; i < print.config().nozzle_diameter.size(); ++i) {
        const double h = print.config().max_layer_height.get_at(i);
        max_layer_height = std::max(max_layer_height, h > 0. ? h : 0.75 * print.config().nozzle_diameter.get_at(i));
    }
    const bool skirt_reaches_rod = print.has_infinite_skirt() ||
        (print.config().skirt_loops > 0 && print.config().skirt_height * max_layer_height > rod_height);
    auto above_rod_y_range = [rod_height](const PrintInstance &instance, coord_t &min_y, coord_t &max_y) -> bool {
        // Skip the mesh walk for the common case of an object whose top, raft included, doesn't reach the rod.
        if (instance.print_object->print_z_max() <= scale_(rod_height))
            return false;
        // Mesh Z this far below the rod prints above it once the raft lifts the object.
        const double rod_z = rod_height - instance.print_object->slicing_parameters().object_print_z_min;
        double ymin = std::numeric_limits<double>::max();
        double ymax = std::numeric_limits<double>::lowest();
        bool   any  = false;
        const Transform3d inst_trafo = instance.model_instance->get_transformation().get_matrix();
        for (const ModelVolume *volume : instance.print_object->model_object()->volumes) {
            if (!volume->is_model_part())
                continue;
            const Transform3d           trafo = inst_trafo * volume->get_transformation().get_matrix();
            const indexed_triangle_set &its   = volume->mesh().its;
            std::vector<double> ys(its.vertices.size()), zs(its.vertices.size());
            for (size_t i = 0; i < its.vertices.size(); ++i) {
                const Vec3d p = trafo * its.vertices[i].cast<double>();
                ys[i] = p.y();
                zs[i] = p.z();
            }
            for (const auto &f : its.indices) {
                if (zs[f(0)] <= rod_z && zs[f(1)] <= rod_z && zs[f(2)] <= rod_z)
                    continue;
                for (int j = 0; j < 3; ++j) {
                    ymin = std::min(ymin, ys[f(j)]);
                    ymax = std::max(ymax, ys[f(j)]);
                }
                any = true;
            }
        }
        if (any) {
            min_y = scaled<coord_t>(ymin);
            max_y = scaled<coord_t>(ymax);
        }
        return any;
    };
    // Place of an instance in print.model()'s object and instance lists, which is the order the user
    // sees in the object list. print.objects() groups the copies of one object by transformation, so
    // it cannot be used for this.
    auto model_position_of = [](const Model &model, const ModelInstance *instance) {
        const ModelObject *object = instance->get_object();
        int object_index = -1;
        for (int index = 0; index < int(model.objects.size()); index++)
            if (model.objects[index] == object) {
                object_index = index;
                break;
            }
        int instance_index = -1;
        for (int index = 0; index < int(object->instances.size()); index++)
            if (object->instances[index] == instance) {
                instance_index = index;
                break;
            }
        return std::make_pair(object_index, instance_index);
    };

    float object_skirt_offset = print.object_skirt_offset();
    std::vector<struct print_instance_info> print_instance_with_bounding_box;
    {
        // sequential_print_horizontal_clearance_valid
        Polygons convex_hulls_other;
        if (polygons != nullptr)
            polygons->clear();
        std::vector<size_t> intersecting_idxs;

        for (const PrintObject *print_object : print.objects()) {
            assert(! print_object->model_object()->instances.empty());
            assert(! print_object->instances().empty());
            
            // Orca: check convex hull intersection for each instance individually to handle rotation/offset differences correctly
            // Now we check that no instance of convex_hull intersects any of the previously checked object instances.
            for (const PrintInstance &instance : print_object->instances()) {
                Polygon convex_hull0 = print_object->model_object()->convex_hull_2d(Geometry::assemble_transform(
                            { 0.0, 0.0, instance.model_instance->get_offset().z() }, instance.model_instance->get_rotation(), instance.model_instance->get_scaling_factor(), instance.model_instance->get_mirror()));

                // Shrink the extruder_clearance_radius a tiny bit, so that if the object arrangement algorithm placed the objects
                // exactly by satisfying the extruder_clearance_radius, this test will not trigger collision.
                object_skirt_offset = print.object_skirt_offset(&convex_hull0, &print_object->config());
                float obj_distance  = print.is_all_objects_are_short() ? scale_(std::max(float(MAX_OUTER_NOZZLE_DIAMETER), object_skirt_offset)/2 - 0.1) : scale_(0.5 * print.config().extruder_clearance_radius.value + object_skirt_offset - 0.1);

                Polygon convex_hull_no_offset = convex_hull0, convex_hull;
                auto tmp = offset(convex_hull_no_offset, obj_distance, jtRound, scale_(0.1));
                if (!tmp.empty()) { // tmp may be empty due to clipper's bug, see STUDIO-2452
                    convex_hull = tmp.front();
                    // instance.shift is a position of a centered object, while model object may not be centered.
                    // Convert the shift from the PrintObject's coordinates into ModelObject's coordinates by removing the centering offset.
                    convex_hull.translate(instance.shift - print_object->center_offset());
                }
                const std::optional<BedExclusionCollision> exclusion_collision = colliding_bed_exclusion(
                    print, *print_object, *instance.model_instance, exclusion_volumes);
                if (exclusion_collision.has_value()) {
                    const std::string collision_message = !exclusion_collision->collision_volume ?
                        (boost::format(L("%1% is too close to exclusion area. There may be collisions when printing.")) % instance.model_instance->get_object()->name).str() :
                        is_auto_filament_map_mode(print.get_filament_map_mode()) && print.is_BBL_printer() ?
                            // TRN %1% is the object name.
                            (boost::format(L("%1% intersects collision volumes for every available extruder.")) % instance.model_instance->get_object()->name).str() :
                            // TRN %1% is the object name, %2% the extruder number counted from 1.
                            (boost::format(L("%1% intersects a collision volume for extruder %2%.")) % instance.model_instance->get_object()->name % (exclusion_collision->extruder_id + 1)).str();
                    if (single_object_exception.string.empty()) {
                        single_object_exception.string = collision_message;
                        // single_object_exception.object = instance.model_instance->get_object();
                        //ORCA: Pass ModelInstance instead of ModelObject
                        single_object_exception.object = instance.model_instance;
                    }
                    else {
                        single_object_exception.string += "\n" + collision_message;
                        single_object_exception.object = nullptr;
                    }
                }

                // if output needed, collect indices (inside convex_hulls_other) of intersecting hulls
                for (size_t i = 0; i < convex_hulls_other.size(); ++i) {
                    if (! intersection(convex_hulls_other[i], convex_hull).empty()) {
                        bool has_exception = false;
                        if (single_object_exception.string.empty()) {
                            single_object_exception.string = (boost::format(L("%1% is too close to others, and collisions may be caused.")) %instance.model_instance->get_object()->name).str();
                            // single_object_exception.object = instance.model_instance->get_object();
                            //ORCA: Pass ModelInstance instead of ModelObject for better selection
                            single_object_exception.object = instance.model_instance;
                            has_exception                  = true;
                        }
                        else {
                            single_object_exception.string += "\n"+(boost::format(L("%1% is too close to others, and collisions may be caused.")) %instance.model_instance->get_object()->name).str();
                            // single_object_exception.object = nullptr; 
                            // ORCA: Keep the first object so jump works
                            // has_exception                  = true;
                            has_exception                  = true;
                        }

                        if (polygons) {
                            intersecting_idxs.emplace_back(i);
                            intersecting_idxs.emplace_back(convex_hulls_other.size());
                        }

                        if (has_exception) break;
                    }
                }
                struct print_instance_info print_info {&instance, convex_hull.bounding_box(), convex_hull};
                print_info.height = instance.print_object->print_z_max();
                print_info.model_position = model_position_of(print.model(), instance.model_instance);
                print_info.object_skirt_offset = object_skirt_offset;
                print_info.has_above_rod = above_rod_y_range(instance, print_info.rod_min_y, print_info.rod_max_y);
                const BoundingBox footprint = print_info.bounding_box.inflated(-scale_(0.5 * print.config().extruder_clearance_radius.value + object_skirt_offset));
                if (print_info.has_above_rod && !skirt_reaches_rod) {
                    // The other instance's footprint is grown by half of extruder_clearance_radius, but the rod
                    // can reach as far as extruder_clearance_dist_to_rod: widen this range by the difference, then
                    // shrink it by the same 0.1 mm tolerance the footprint test uses. Never past the footprint
                    // itself, so plates that pass the footprint test still validate.
                    const coord_t extra = scaled<coord_t>(std::max(0., print.config().extruder_clearance_dist_to_rod.value - 0.5 * print.config().extruder_clearance_radius.value));
                    print_info.rod_min_y = std::max(print_info.rod_min_y + scaled<coord_t>(0.1) - extra, footprint.min.y());
                    print_info.rod_max_y = std::min(print_info.rod_max_y - scaled<coord_t>(0.1) + extra, footprint.max.y());
                } else {
                    // Below the rod, or with a skirt that reaches it, test the footprint as before. On printers whose
                    // lid clearance is lower than the rod's, overlapping a later instance is what lets an
                    // object below the rod use the rod height instead of the lid height.
                    print_info.rod_min_y = footprint.min.y();
                    print_info.rod_max_y = footprint.max.y();
                }
                print_instance_with_bounding_box.push_back(std::move(print_info));
                convex_hulls_other.emplace_back(std::move(convex_hull));
            }
        }
        if (!intersecting_idxs.empty()) {
            // use collected indices (inside convex_hulls_other) to update output
            std::sort(intersecting_idxs.begin(), intersecting_idxs.end());
            intersecting_idxs.erase(std::unique(intersecting_idxs.begin(), intersecting_idxs.end()), intersecting_idxs.end());
            for (size_t i : intersecting_idxs) {
                polygons->emplace_back(std::move(convex_hulls_other[i]));
            }
        }
    }

    // calc sort order
    double hc1              = scale_(print.config().extruder_clearance_height_to_lid); // height to lid
    double hc2              = scale_(print.config().extruder_clearance_height_to_rod); // height to rod
    double printable_height = scale_(print.config().printable_height);

    // Print each instance that reaches above hc2 after every instance that overlaps that part of it in Y, keeping list
    // order where possible. With no valid order, keep the list order so the check below reports the collision.
    {
        const size_t n = print_instance_with_bounding_box.size();

        // Order by place in the model's object and instance lists. Copies of one object share an object
        // index, and print.objects() lists them grouped by transformation, so the instance index is what
        // keeps them in their list order. No key repeats, so the sort does not depend on being stable.
        std::vector<size_t> fallback_order(n);
        for (size_t i = 0; i < n; ++i) fallback_order[i] = i;
        std::sort(fallback_order.begin(), fallback_order.end(), [&](size_t l, size_t r) {
            return print_instance_with_bounding_box[l].model_position < print_instance_with_bounding_box[r].model_position;
        });

        std::vector<size_t> list_position(n);
        for (size_t k = 0; k < n; ++k)
            list_position[fallback_order[k]] = k;
        auto by_list_position = [&list_position](size_t l, size_t r) { return list_position[l] < list_position[r]; };

        // Mirrors the vertical-clearance check below: the part of the potentially-too-tall instance
        // the rod can hit (see rod_min_y) is tested against the other instance's inflated footprint,
        // i.e. everywhere the nozzle can be while that instance prints.
        auto overlaps_in_y = [&](size_t tall_idx, size_t other_idx) {
            const auto &A = print_instance_with_bounding_box[tall_idx];
            if (!A.has_above_rod)
                return false;
            auto &bbB = print_instance_with_bounding_box[other_idx].bounding_box;
            auto  inter_min = std::max(A.rod_min_y, bbB.min.y());
            auto  inter_max = std::min(A.rod_max_y, bbB.max.y());
            return inter_max - inter_min > 0;
        };

        std::vector<size_t> must_be_last;
        for (size_t i = 0; i < n; ++i)
            if (print_instance_with_bounding_box[i].height > hc1)
                must_be_last.push_back(i);

        bool solved = false;
        std::vector<size_t> solved_order;

        if (must_be_last.size() <= 1) {
            size_t last_idx = must_be_last.empty() ? size_t(-1) : must_be_last.front();

            // Edge b -> a means "b must be scheduled before a".
            std::vector<std::vector<size_t>> adj(n);
            std::vector<int> indegree(n, 0);
            bool infeasible = false;
            for (size_t a = 0; a < n && !infeasible; ++a) {
                if (a == last_idx) continue;
                if (!print_instance_with_bounding_box[a].has_above_rod) continue; // nothing reaches the rod: no constraint
                for (size_t b = 0; b < n; ++b) {
                    if (b == a) continue;
                    if (!overlaps_in_y(a, b)) continue;
                    if (b == last_idx) {
                        // 'a' can't tolerate the last-placed instance printing after it while
                        // overlapping it, and the last instance can't be moved earlier by
                        // definition (nothing else may be scheduled after it) -> unsolvable.
                        infeasible = true;
                        break;
                    }
                    adj[b].push_back(a);
                    indegree[a]++;
                }
            }

            if (!infeasible) {
                // Kahn's algorithm; ties are broken by place in the list so the result is
                // the minimal perturbation of the incoming order, not an arbitrary one.
                std::vector<size_t> ready;
                for (size_t i = 0; i < n; ++i)
                    if (i != last_idx && indegree[i] == 0)
                        ready.push_back(i);
                std::sort(ready.begin(), ready.end(), by_list_position);

                std::vector<size_t> order;
                order.reserve(n);
                while (!ready.empty()) {
                    size_t cur = ready.front();
                    ready.erase(ready.begin());
                    order.push_back(cur);
                    for (size_t nxt : adj[cur]) {
                        if (--indegree[nxt] == 0) {
                            auto pos = std::upper_bound(ready.begin(), ready.end(), nxt, by_list_position);
                            ready.insert(pos, nxt);
                        }
                    }
                }

                if (last_idx != size_t(-1))
                    order.push_back(last_idx);

                if (order.size() == n) {
                    solved = true;
                    solved_order = std::move(order);
                }
                // else: a cycle among mutually Y-overlapping, over-hc2 instances -> genuinely
                // unsolvable; fall through to the fallback order below.
            }
        }
        // else: more than one instance requires the single "last" slot -> genuinely unsolvable.

        // In By Object mode the object list is the print order the user set, so say when the print
        // differs from it, naming the instances held back to clear the rod: those printed later than
        // their place in the list. The first of them is the jump target.
        if (warning != nullptr && solved && solved_order != fallback_order) {
            for (size_t k = 0; k < n; ++k) {
                if (k <= list_position[solved_order[k]])
                    continue;
                const ModelInstance *held_back = print_instance_with_bounding_box[solved_order[k]].print_instance->model_instance;
                const std::string    line      = (boost::format(L("%1% is printed later than its place in the object list, to avoid a collision.")) % held_back->get_object()->name).str();
                if (warning->string.empty()) {
                    warning->string = line;
                    // ORCA: Pass ModelInstance instead of ModelObject, so the notification can jump to it
                    warning->object = held_back;
                } else
                    warning->string += "\n" + line;
            }
            warning->is_warning = true;
        }

        {
            std::vector<print_instance_info> reordered;
            reordered.reserve(n);
            for (size_t idx : (solved ? solved_order : fallback_order))
                reordered.emplace_back(print_instance_with_bounding_box[idx]);
            print_instance_with_bounding_box = std::move(reordered);
        }

        for (auto &inst : print_instance_with_bounding_box)
            BOOST_LOG_TRIVIAL(debug) << "after sequential-print ordering, print_instance "
                                     << inst.print_instance->model_instance->get_object()->name
                                     << ", model_position: " << inst.model_position.first << "/" << inst.model_position.second
                                     << ", height: " << inst.height
                                     << (solved ? " [reordered for clearance]" : " [object-list order]");
    }
    // sequential_print_vertical_clearance_valid
    {
        // if objects are not overlapped on y-axis, they will not collide even if they are taller than extruder_clearance_height_to_rod
        int print_instance_count = print_instance_with_bounding_box.size();
        std::map<const PrintInstance*, std::pair<Polygon, float>> too_tall_instances;
        for (int k = 0; k < print_instance_count; k++)
        {
            auto inst = print_instance_with_bounding_box[k].print_instance;
            // 只需要考虑喷嘴到滑杆的偏移量，这个比整个工具头的碰撞半径要小得多
            // Only the offset from the nozzle to the slide bar needs to be considered, which is much smaller than the collision radius of the entire tool head.
            // ORCA: test only the part of this instance the rod can hit (see rod_min_y).
            const auto &info_k = print_instance_with_bounding_box[k];
            const coord_t iy1 = info_k.rod_min_y;
            const coord_t iy2 = info_k.rod_max_y;
            (const_cast<ModelInstance*>(inst->model_instance))->arrange_order = k+1;
            double height = (k == (print_instance_count - 1))?printable_height:hc1;

            for (int i = k+1; i < print_instance_count; i++)
            {
                auto& p = print_instance_with_bounding_box[i].print_instance;
                auto bbox2 = print_instance_with_bounding_box[i].bounding_box;
                auto py1 = bbox2.min.y();
                auto py2 = bbox2.max.y();
                auto inter_min = std::max(iy1, py1); // min y of intersection
                auto inter_max = std::min(iy2, py2); // max y of intersection. length=max_y-min_y>0 means intersection exists
                if (inter_max - inter_min > 0) {
                    height = hc2;
                    break;
                }
            }
            if (height < info_k.height)
                too_tall_instances[inst] = std::make_pair(print_instance_with_bounding_box[k].hull_polygon, unscaled<double>(height));
        }

        if (too_tall_instances.size() > 0) {
            //return {, inst->model_instance->get_object()};
            for (auto& iter: too_tall_instances) {
                if (single_object_exception.string.empty()) {
                    single_object_exception.string = (boost::format(L("%1% is too tall, and collisions will be caused.")) %iter.first->model_instance->get_object()->name).str();
                    single_object_exception.object = iter.first->model_instance->get_object();
                }
                else {
                    single_object_exception.string += "\n" + (boost::format(L("%1% is too tall, and collisions will be caused.")) %iter.first->model_instance->get_object()->name).str();
                    single_object_exception.object = nullptr;
                }
                if (height_polygons)
                    height_polygons->emplace_back(std::move(iter.second));
            }
        }
    }

    return single_object_exception;
}

//BBS
static StringObjectException layered_print_cleareance_valid(const Print &print, StringObjectException *warning)
{
    std::vector<const PrintInstance*> print_instances_ordered = sort_object_instances_by_model_order(print, true);
    if (print_instances_ordered.size() < 1)
        return {};

    const auto& print_config = print.config();
    const Vec3d print_origin = print.get_plate_origin();
    const std::vector<std::vector<BedExcludeRegion>> exclusion_volumes = translated_bed_exclusion_volumes_by_extruder(print);
    const Polygons prime_tower_exclude_polys = full_height_bed_exclusion_polygons(translated_bed_exclusion_volumes(print));

    Pointfs wrapping_detection_area = print_config.wrapping_exclude_area.values;
    Polygon wrapping_poly;
    for (size_t i = 0; i < wrapping_detection_area.size(); ++i) {
        auto pt = wrapping_detection_area[i];
        wrapping_poly.points.emplace_back(scale_(pt.x() + print_origin.x()), scale_(pt.y() + print_origin.y()));
    }

    Polygons convex_hulls_other;
    // Orca: check convex hull intersection for each instance individually
    for (auto& inst : print_instances_ordered) {
        Polygons current_instance_hulls;
        for (const ModelVolume *v : inst->print_object->model_object()->volumes) {
            if (!v->is_model_part()) continue;
            
            auto volume_hull = v->get_convex_hull_2d(Geometry::assemble_transform(Vec3d::Zero(), inst->model_instance->get_rotation(),
                                                                                  inst->model_instance->get_scaling_factor(), inst->model_instance->get_mirror()));
            volume_hull.translate(inst->shift - inst->print_object->center_offset());

            if (print_config.enable_wrapping_detection.value && !intersection(wrapping_poly, volume_hull).empty()) {
                // return {inst->model_instance->get_object()->name + L(" is too close to clumping detection area, there may be collisions when printing.") + "\n",
                //        inst->model_instance->get_object()};
                //ORCA: Pass ModelInstance instead of ModelObject
                return {(boost::format(L("%1% is too close to the clumping detection area. There may be collisions when printing.")) % inst->model_instance->get_object()->name).str() + "\n",
                        inst->model_instance};
            }
            current_instance_hulls.emplace_back(volume_hull);
        }
        if (const std::optional<BedExclusionCollision> exclusion_collision = colliding_bed_exclusion(
                print, *inst->print_object, *inst->model_instance, exclusion_volumes); exclusion_collision.has_value()) {
            const std::string message = !exclusion_collision->collision_volume ?
                (boost::format(L("%1% is too close to exclusion area. There may be collisions when printing.")) % inst->model_instance->get_object()->name).str() :
                is_auto_filament_map_mode(print.get_filament_map_mode()) && print.is_BBL_printer() ?
                    (boost::format(L("%1% intersects collision volumes for every available extruder.")) % inst->model_instance->get_object()->name).str() :
                    (boost::format(L("%1% intersects a collision volume for extruder %2%.")) % inst->model_instance->get_object()->name % (exclusion_collision->extruder_id + 1)).str();
            return {message + "\n", inst->model_instance};
        }

        if (!intersection(convex_hulls_other, current_instance_hulls).empty()) {
            if (warning) {
                if (warning->string.empty()) {
                    warning->string = (boost::format(L("%1% is too close to others, and collisions may be caused.")) % inst->model_instance->get_object()->name).str();
                    // warning->object = inst->model_instance->get_object();
                    //ORCA: Pass ModelInstance instead of ModelObject for better selection
                    warning->object = inst->model_instance;
                } else {
                    warning->string += "\n" + (boost::format(L("%1% is too close to others, and collisions may be caused.")) % inst->model_instance->get_object()->name).str();
                    // ORCA: Keep the first object so jump works
                    if (!warning->object) warning->object = inst->model_instance;
                }
                warning->is_warning = true;
                warning->type = STRING_EXCEPT_OBJECT_COLLISION_IN_LAYER_PRINT;
            }
        }
        append(convex_hulls_other, current_instance_hulls);
    }

    //BBS: add the wipe tower check logic
    const PrintConfig &       config   = print.config();
    // Custom G-code tool changes (MultiAsSingle) build a real tower on a plate whose objects
    // all use one filament, so they have to be counted or the hull below collapses to a point.
    int                 filaments_count = print.extruders(true).size();
    int                 plate_index = print.get_plate_index();
    const Vec3d         plate_origin = print.get_plate_origin();
    float               x            = config.wipe_tower_x.get_at(plate_index) + plate_origin(0);
    float               y            = config.wipe_tower_y.get_at(plate_index) + plate_origin(1);
    float               a            = config.wipe_tower_rotation_angle.value;
    //float               v            = config.wiping_volume.value;

    // The estimate resolves the effective width (a rib wall squares the tower).
    const WipeTowerData &wipe_tower_estimate = print.wipe_tower_data(filaments_count);
    float                width               = wipe_tower_estimate.width;
    float                depth               = wipe_tower_estimate.depth;
    float                brim_width          = wipe_tower_estimate.brim_width;

    Polygons convex_hulls_temp;
    if (print.has_wipe_tower()) {
        if (!print.is_step_done(psWipeTower)) {
            Polygon wipe_tower_convex_hull;
            wipe_tower_convex_hull.points.emplace_back(scale_(x), scale_(y));
            wipe_tower_convex_hull.points.emplace_back(scale_(x + width), scale_(y));
            wipe_tower_convex_hull.points.emplace_back(scale_(x + width), scale_(y + depth));
            wipe_tower_convex_hull.points.emplace_back(scale_(x), scale_(y + depth));
            wipe_tower_convex_hull.rotate(Geometry::deg2rad(a), Point(scale_(x), scale_(y)));
            convex_hulls_temp.push_back(wipe_tower_convex_hull);
        } else {
            //here, wipe_tower_polygon is not always convex.
            Polygon wipe_tower_polygon;
            if (print.wipe_tower_data().wipe_tower_mesh_data)
                wipe_tower_polygon = print.wipe_tower_data().wipe_tower_mesh_data->bottom;
            wipe_tower_polygon.rotate(Geometry::deg2rad(a));
            wipe_tower_polygon.translate(Point(scale_(x), scale_(y)));
            convex_hulls_temp.push_back(wipe_tower_polygon);
        }
    }
    // Post-generation the mesh bottom already carries the brim. Pre-generation the body grows
    // by the brim only when its width is explicit; the auto brim and a Type2 cone base depend on
    // the tower height, exact only once generated, so they only warn here - the exact footprint
    // is re-checked in _make_wipe_tower.
    const bool exact_footprint     = print.is_step_done(psWipeTower);
    Polygons   tower_polys_checked = (!exact_footprint && config.prime_tower_brim_width.value >= 0) ?
                                         offset(convex_hulls_temp, float(scale_(brim_width))) :
                                         convex_hulls_temp;
    Polygons tower_polys_estimated;
    if (!exact_footprint && !convex_hulls_temp.empty()) {
        double max_height = 0.;
        for (const PrintObject *object : print.objects())
            max_height = std::max(max_height, unscale_(object->size().z()));
        Polygon base = estimate_wipe_tower_first_layer_outline(config, print.wipe_tower_type(), width, depth, max_height);
        base.rotate(Geometry::deg2rad(a));
        base.translate(Point(scale_(x), scale_(y)));
        tower_polys_estimated = offset(base, float(scale_(brim_width)));
    }
    // Object proximity stays a body-only warning: brim near-misses would newly warn on
    // many setups that print fine.
    if (!intersection(convex_hulls_other, convex_hulls_temp).empty()) {
        if (warning) {
            warning->string += L("Prime tower is too close to others, and collisions may be caused.\n");
        }
    }
    if (!intersection(prime_tower_exclude_polys, tower_polys_checked).empty()) {
        return {L("Prime tower is too close to an exclusion area, and collisions will be caused.\n")};
    }
    if (print_config.enable_wrapping_detection.value && !intersection({wrapping_poly}, tower_polys_checked).empty()) {
        return {L("Prime tower is too close to the clumping detection area, and collisions will be caused.\n")};
    }
    if (warning && !intersection(prime_tower_exclude_polys, tower_polys_estimated).empty()) {
        warning->string += L("Prime tower is too close to an exclusion area. There may be collisions when printing.") + "\n";
    }
    if (warning && print_config.enable_wrapping_detection.value && !intersection({wrapping_poly}, tower_polys_estimated).empty()) {
        warning->string += L("Prime tower is too close to the clumping detection area. There may be collisions when printing.") + "\n";
    }
    // No gate on "is there a tower": one that is not printed estimates to zero, so the hulls
    // are degenerate and every check passes. Re-deriving it here missed the wrapping-detection
    // tower on a single-filament plate.
    Polygons    printable_polys = print.get_extruder_shared_printable_polygon();
    const Point plate_shift(scale_(plate_origin.x()), scale_(plate_origin.y()));
    for (Polygon &p : printable_polys)
        p.translate(plate_shift);
    if (!diff(tower_polys_checked, printable_polys).empty()) {
        // Moving the tower does not help when no area is reached by every extruder.
        if (printable_polys.empty())
            return {L("The extruder printable areas share no common area, so the prime tower cannot be printed.\n")};
        return {L("Prime tower is partially outside the printable area, and it cannot be printed.\n")};
    }
    if (warning && !diff(tower_polys_estimated, printable_polys).empty())
        warning->string += L("Prime tower is partially outside the printable area, and it cannot be printed.\n");
    return {};
}

// Height-range spiral vase: the regions of one spiral band are printed as a single continuous wall,
// so they must be perimeter compatible. Global spiral vase mode is validated in Print::validate().
static StringObjectException validate_range_spiral_vase_regions(const Print &print)
{
    for (const PrintObject *object : print.objects()) {
        const PrintObjectRegions *shared_regions = object->shared_regions();
        if (shared_regions == nullptr)
            continue;
        for (const PrintObjectRegions::LayerRangeRegions &layer_range : shared_regions->layer_ranges) {
            if (!dynamic_config_range_spiral_mode(layer_range.config))
                continue;
            const PrintRegion *reference = nullptr;
            for (const PrintObjectRegions::VolumeRegion &volume_region : layer_range.volume_regions) {
                const PrintRegion *region = volume_region.region;
                if (region == nullptr)
                    continue;
                if (reference == nullptr)
                    reference = region;
                else if (!Layer::is_perimeter_compatible(print, *reference, *region))
                    return { L("Spiral (vase) mode does not work when an object contains more than one material."), nullptr, "range_spiral_mode" };
            }
        }
    }
    return {};
}

StringObjectException Print::validate(std::vector<StringObjectException> *warnings, Polygons* collison_polygons, std::vector<std::pair<Polygon, float>>* height_polygons) const
{
    auto add_warning = [warnings](StringObjectException w) {
        w.is_warning = true;
        if (warnings != nullptr)
            warnings->push_back(std::move(w));
    };
    auto warn = [&](std::string msg, std::string opt_key = "", const ObjectBase* object = nullptr) {
        StringObjectException w;
        w.string  = std::move(msg);
        w.opt_key = std::move(opt_key);
        w.object  = object;
        add_warning(std::move(w));
    };

    std::vector<unsigned int> extruders = this->extruders();
    unsigned int nozzles = m_config.nozzle_diameter.size();

    if (m_objects.empty())
        return {std::string()};

    if (extruders.empty())
        return { L("No extrusions under current settings.") };

    // Orca: on a printer that addresses a filament slot as a physical tool, a used slot past the
    // configured tool count can emit a tool the machine does not have. Warn without blocking.
    // Bambu Lab and single-extruder multi-material printers map several filaments onto a nozzle.
    const size_t tool_count = nozzles;
    if (!this->is_BBL_printer() && !m_config.single_extruder_multi_material.value) {
        // extruders includes the wipe tower. Add plate tool changes that match ToolOrdering's mode,
        // sequence and index conditions, then expand mixed slots. Layers do not exist yet here, so
        // a change stored above the final printed layer can still be included.
        std::vector<unsigned int> used = extruders;
        const unsigned int         num_filaments = unsigned(m_config.filament_diameter.size());
        const CustomGCode::Info    custom_gcodes = m_model.get_curr_plate_custom_gcodes();
        if (num_filaments > 1 && this->object_extruders().size() == 1 &&
            m_config.print_sequence != PrintSequence::ByObject &&
            custom_gcodes.mode == CustomGCode::MultiAsSingle) {
            for (const CustomGCode::Item &item : custom_gcodes.gcodes) {
                if (item.type != CustomGCode::ToolChange)
                    continue;
                // ToolOrdering uses 1-based item.extruder and clamps values above the filament
                // count to T0; skip invalid or clamped values rather than underflowing.
                if (item.extruder < 1 || size_t(item.extruder) > num_filaments)
                    continue;
                used.push_back(unsigned(item.extruder - 1));
            }
        }
        used = expand_mixed_filaments(used, m_config.filament_is_mixed.values, m_config.filament_mixed_components.values);

        std::vector<unsigned int> missing;
        for (unsigned int slot : used)
            if (slot >= tool_count)
                missing.push_back(slot + 1);
        std::sort(missing.begin(), missing.end());
        missing.erase(std::unique(missing.begin(), missing.end()), missing.end());
        if (!missing.empty()) {
            std::string slot_list;
            for (size_t i = 0; i < missing.size(); ++i) {
                if (i > 0)
                    slot_list += ", ";
                slot_list += std::to_string(missing[i]);
            }
            // TRN %1% is a comma-separated list of 1-based filament slots, %2% the configured tool count.
            warn(Slic3r::format(L("The print uses filament slots past the configured tool count (used: %1%; configured: %2%). The generated G-code may use a tool the printer does not have."),
                               slot_list, tool_count));
        }
    }

    // A flow ratio of 0 would extrude nothing, and a nil one would write NaN extrusion lengths.
    {
        const std::vector<double> &flow_ratios = m_config.filament_flow_ratio.values;
        const std::vector<int>    &self_index  = m_config.filament_self_index.values;
        for (size_t column = 0; column < flow_ratios.size(); ++column) {
            // filament_self_index maps a column to its filament once the filament arrays hold one column per variant
            const unsigned int filament_id = self_index.size() == flow_ratios.size() ? self_index[column] - 1 : column;
            if (flow_ratios[column] > 0. || !std::binary_search(extruders.begin(), extruders.end(), filament_id))
                continue;
            StringObjectException err;
            // TRN %1% is the filament number as shown in the filament list, starting from 1.
            err.string  = Slic3r::format(L("The flow ratio of filament %1% must be greater than 0."), filament_id + 1);
            err.opt_key = "filament_flow_ratio";
            return err;
        }
    }

    // IDEX/IQEX: block multi-color in non-primary parallel modes when the active
    // configuration can't physically support it (no within-gantry toolchange path
    // or MMU lane sharing). See imex_multicolor_block_reason() for the full rule.
    // Both IMEX checks below need the active mode's tools string and its declared primary,
    // so imex_resolve_routing() derives them once for the whole block -- and is the same call
    // the plater's pre-slice warning makes, so the two cannot describe the plate differently.
    // Note this block is NOT gated on extruders.size() > 1: the primary
    // routing check applies to a single-filament plate too, which is its most common case.
    if (m_config.is_imex.value && !m_objects.empty()) {
        const std::string& parallel_mode = m_objects.front()->config().imex_parallel_mode.value;
        if (!parallel_mode.empty() && parallel_mode != kImexPrimaryMode) {
            // Tool changes added from the layer slider switch heads mid-print as a painted color
            // does, so they count here, as the plate's warning badge counts them.
            const std::vector<unsigned int> imex_extruders = this->extruders(/*conside_custom_gcode=*/true);
            std::vector<int> used_filaments_0b;
            std::vector<int> used_slots_1b;
            used_filaments_0b.reserve(imex_extruders.size());
            used_slots_1b.reserve(imex_extruders.size());
            for (unsigned int e : imex_extruders) {
                used_filaments_0b.push_back((int)e);
                used_slots_1b.push_back((int)e + 1);
            }

            // The active mode's tools string, its declared primary, and whether this plate's
            // filaments reach that primary are all derived ONCE, here. The plater's pre-slice
            // warning (collect_imex_warnings) makes the identical call, so the sentence it
            // shows before slicing and the refusal below cannot describe the plate
            // differently. An unresolved mode, and a mode the tools array is too short to
            // cover, both yield an empty roster and no primary.
            const ImexRouting routing = imex_resolve_routing(m_config, parallel_mode, used_slots_1b,
                                                             m_config.physical_extruder_map);

            // A mixed filament is blended at the nozzle by its component toolheads, and a
            // parallel mode is already using those toolheads to print copies or mirrors, so
            // the two cannot run at once -- regardless of where the components are routed.
            //
            // Runs before BOTH rules below. Against the routing rule it would otherwise be
            // reported as merely unrouted: mixed slots are kept at the tail of the filament
            // arrays, past the physical filament count, so on a printer whose logical extruder
            // count equals that count they fall outside physical_extruder_map and resolve to no
            // head. Against the multi-color rule, a mixed slot plus any second filament trips
            // the >1 gate and earns a lecture about gantry topology the user never configured.
            // Being unsupported outright, this dominates both.
            {
                const auto& is_mixed = m_config.filament_is_mixed.values;
                if (std::any_of(used_filaments_0b.begin(), used_filaments_0b.end(),
                                [&](int slot) { return slot >= 0 && slot < (int) is_mixed.size() && is_mixed[slot]; })) {
                    StringObjectException err;
                    // "Mixed filament" is the term the rest of the UI uses -- the button that
                    // creates one, and the sibling refusal for the wipe tower filament.
                    err.string = L("Mixed filaments are not supported in IDEX/IQEX parallel modes. "
                                   "Switch this plate to Primary mode.");
                    err.object = m_objects.front();
                    return err;
                }
            }

            // Multi-color has the more specific rule and its remedies are self-contained
            // (an MMU manifold sharing one head cannot be fixed by switching mode), so it runs
            // ahead of the routing block below, which would otherwise mask it with advice that
            // leads to this error on the next slice. validate() returns on the first error.
            if (used_filaments_0b.size() > 1) {
                const std::string reason = imex_multicolor_block_reason(
                    parallel_mode,
                    routing.active_tools,
                    m_config.imex_tools_per_gantry.value,
                    used_filaments_0b,
                    m_config.physical_extruder_map);
                if (!reason.empty())
                    return { reason };
            }

            // The IMEX Primary tool prints the sliced paths directly, so it can only use a
            // filament the printer's physical_extruder_map routes to it. The ghost filament
            // picker already enforces this for the secondary tools; the primary's filament
            // comes from the ordinary object filament selector, which has no IMEX awareness,
            // so nothing detected the mismatch. collect_imex_warnings() reads the SAME
            // routing.primary_logical off the same derivation, and discards it into a display
            // fallback so its warning still has a filament to name.
            //
            // Blocks rather than warns, matching the multi-color rule above -- but on intent,
            // not on physics, and the distinction matters to anyone tempted to relax it. The
            // emitter does not use the declared primary: it re-derives an effective one from
            // the filament actually in use (GCode.cpp's initial_extruder_id -> pem lookups), so
            // a plate whose only filament sits on a Span tool sharing the primary's gantry does
            // produce coherent G-code. It is refused anyway. A parallel mode exists to run
            // carriages in parallel; a single-colour plate riding one span lane is not that, and
            // silently accepting it would make the mode's declared roster meaningless.
            //
            // Where the routed head is absent from the mode's active tools the plate is broken
            // outright, not merely off-intent: the 1st->2nd layer temperature
            // branch (GCode.cpp, mutually exclusive with the standard path) skips it too, so
            // that head holds nozzle_temperature_initial_layer for the whole job. First-layer
            // temperatures are unaffected -- _print_first_layer_extruder_temperatures is not
            // IMEX-branched -- so this is a stuck-hot nozzle, not a cold one.
            //
            // `primary_unrouted` is the whole condition: a declared primary, a populated
            // routing map, and nothing used reaching it. Blended slots would also read as
            // unrouted -- they sit past the map by construction -- but they never get here,
            // the mixed-filament rule above returns first.
            if (routing.primary_unrouted) {
                std::string routed_list;
                for (int head : routing.routed_heads)
                    routed_list += (routed_list.empty() ? "T" : ", T") + std::to_string(head + 1);
                // Print::apply() normalises physical_extruder_map through
                // effective_physical_extruder_map (PrintApply.cpp) before validate() runs, so
                // an unauthored map arrives here as the identity and every slot is in range.
                // What is left is a printer with more filaments than logical extruders, where
                // the tail slots fall outside the map. Narrow, but without this the sentence
                // ends in a dangling "on .".
                StringObjectException err;
                if (routed_list.empty())
                    err.string = Slic3r::format(
                        // TRN %1% is the IDEX/IQEX mode name, %2% the tool number.
                        L("IDEX/IQEX mode \"%1%\" prints with T%2%, but none of this plate's filaments are on a configured tool. "
                          "Assign a filament loaded on T%2%, or switch this plate to Primary mode."),
                        parallel_mode, routing.primary_phys + 1);
                else
                    err.string = Slic3r::format(
                        // TRN %1% is the IDEX/IQEX mode name, %2% the tool number, %3% a list of tools such as "T1, T2".
                        L("IDEX/IQEX mode \"%1%\" prints with T%2%, but this plate's filaments are on %3%. "
                          "Assign a filament loaded on T%2%, or switch this plate to Primary mode."),
                        parallel_mode, routing.primary_phys + 1, routed_list);
                // Gives the notification a "Jump to <object>" link, which selects the object
                // and switches to Prepare -- directly enabling the first suggested remedy.
                err.object = m_objects.front();
                return err;
            }
        }
    }

    // Belt printer validation: incompatible features.
    if (m_config.belt_printer.value) {
        for (const PrintObject *object : m_objects) {
            if (object->config().raft_layers > 0)
                return { L("Raft is not compatible with belt printer mode.") };
        }
        if (m_config.draft_shield != dsDisabled)
            return { L("Draft shield is not compatible with belt printer mode.") };

        // Belt brim spans many layers and owns the layers below the object, which
        // spiral vase cannot share. The prime tower setting is no obstacle: belt
        // printers never print the classic tower, and the belt purge prism is an
        // ordinary object that never takes a brim.
        if (this->has_belt_brim()) {
            if (m_config.spiral_mode.value)
                return { L("Brim is not compatible with spiral vase mode on a belt printer. "
                           "Disable one of them.") };
        }

        for (const PrintObject *object : m_objects) {
            const PrintObjectConfig &ocfg = object->config();
            // Mirror PrintObject::has_belt_brim(): an inner-only brim needs a positive
            // brim_width (leading/extra widen only the outer ring), so keep this
            // predicate in step or the belt-brim warnings below would fire for a brim
            // that has_belt_brim() rejects.
            const bool wants_brim = ocfg.brim_type != btNoBrim
                                 && (ocfg.brim_type == btInnerOnly
                                         ? ocfg.brim_width.value > 0.
                                         : (ocfg.brim_width.value > 0. || ocfg.leading_brim_length.value > 0.
                                            || ocfg.extra_brim_width.value > 0.));
            if (! wants_brim)
                continue;

            if (! this->has_tilted_belt()) {
                if (std::abs(m_config.belt_slice_rotation_angle.value) > BELT_BRIM_MAX_TILT_DEG)
                    warn(L("The belt is too steep for a brim, so no brim will be generated."),
                         "brim_width", object->model_object());
                else
                    warn(L("A brim is only generated when the belt is tilted. Set a belt tilt angle, "
                           "or remove the brim setting."),
                         "brim_type", object->model_object());
            }

            if (ocfg.brim_type == btAutoBrim || ocfg.brim_type == btEar || ocfg.brim_type == btPainted)
                warn(L("Belt printers support outer and inner brim only. Auto, Mouse ear and Painted "
                       "brim are printed as Outer brim only, using Brim width."),
                     "brim_type", object->model_object());

            if (ocfg.leading_brim_length.value > 0. && ocfg.brim_object_gap.value > 0.)
                warn(L("Brim-object gap separates the leading brim from the object's leading edge, "
                       "which is the edge it is meant to anchor. Set the gap to 0 when using leading "
                       "brim length."),
                     "brim_object_gap", object->model_object());
        }
        if (this->has_belt_brim() && m_objects.size() > 1)
            warn(L("Leading brim length extends ahead of each object along the belt, and Arrange does "
                   "not reserve that space. Leave room between objects."),
                 "leading_brim_length");
    } else {
        // "Leading edge only" describes where a part meets a moving belt, so it has no
        // meaning on a fixed bed.  Brim.cpp prints it as an ordinary outer brim rather
        // than silently producing nothing; say so.
        for (const PrintObject *object : m_objects)
            if (object->config().brim_type == btLeadingEdgeOnly)
                warn(L("\"Leading edge only\" brim applies to belt printers. On this printer it is "
                       "printed as an ordinary outer brim."),
                     "brim_type", object->model_object());
    }

    // Orca: a gradient mixed filament only renders its gradient with "Mixed color sublayer" on;
    // without it ToolOrdering::resolve_mixed_filaments prints one whole component per layer and
    // the gradient is dropped silently. extruders() already covers painting, height ranges,
    // per-feature filament ids and supports, and still lists mixed slots under their own id here.
    if (!m_config.enable_mixed_color_sublayer.value) {
        const auto &is_mixed = m_config.filament_is_mixed.values;
        const auto &gradient = m_config.filament_mixed_gradient.values;
        if (std::any_of(extruders.begin(), extruders.end(), [&](unsigned int e) {
                return e < is_mixed.size() && is_mixed[e] && e < gradient.size() && gradient[e]; }))
            warn(L("A gradient mixed filament is used, but 'Mixed color sublayer' is disabled. The gradient will not be printed."),
                 "enable_mixed_color_sublayer");
    }

    if (nozzles < 2 && extruders.size() > 1) {
        auto ret = check_multi_filament_valid(*this);
        if (!ret.string.empty())
        {
            ret.type = STRING_EXCEPT_FILAMENTS_DIFFERENT_TEMP;
            if (ret.is_warning) {
                add_warning(ret);
            }else
                return ret;
        }
    }

    if (m_config.print_sequence == PrintSequence::ByObject && (m_objects.size() > 1 || m_objects[0]->instances().size() > 1)) {
        if (m_config.timelapse_type == TimelapseType::tlSmooth)
            return {L("Smooth mode of timelapse is not supported when \"by object\" sequence is enabled.")};

        if (m_config.enable_wrapping_detection) {
            StringObjectException clumping_detection_setting_err;
            clumping_detection_setting_err.string = L("Clumping detection is not supported when \"by object\" sequence is enabled.");
            clumping_detection_setting_err.opt_key = "enable_wrapping_detection";
            return clumping_detection_setting_err;
        }

        //BBS: refine seq-print validation logic
        StringObjectException order_warning;
        auto ret = sequential_print_clearance_valid(*this, collison_polygons, height_polygons, &order_warning);
        if (!ret.string.empty()) {
            ret.type = STRING_EXCEPT_OBJECT_COLLISION_IN_SEQ_PRINT;
            return ret;
        }
        if (!order_warning.string.empty())
            add_warning(order_warning);
    }
    else {
        //BBS
        StringObjectException layer_warning;
        auto ret = layered_print_cleareance_valid(*this, &layer_warning);
        if (!ret.string.empty()) {
            ret.type = STRING_EXCEPT_OBJECT_COLLISION_IN_LAYER_PRINT;
            return ret;
        }
        if (!layer_warning.string.empty())
            add_warning(layer_warning);

        // Orca: a compacted prime tower drags the nozzle back down to the plate on every toolchange, so
        // tall objects collide with it much like they do in sequential printing. Checking it here rather
        // than only during slicing is what lets the plater show the collision area and the height limit
        // while the plate is still being arranged.
        ret = compacted_wipe_tower_clearance_valid(*this, collison_polygons, height_polygons);
        if (!ret.string.empty()) {
            ret.type = STRING_EXCEPT_OBJECT_COLLISION_IN_LAYER_PRINT;
            return ret;
        }
    }

    if (m_config.belt_printer.value && m_config.enable_belt_purge_tower.value
        && m_config.print_sequence == PrintSequence::ByObject
        && extruders.size() > 1) {
        StringObjectException warningtemp;
        warningtemp.string     = L("The belt purge tower is not generated in \"By object\" print sequence; "
                                   "filament changes will not be purged.");
        warningtemp.opt_key    = "enable_belt_purge_tower";
        warningtemp.is_warning = true;
        add_warning(warningtemp);
    }

    // The purge tower is a model object the GUI creates and sizes; libslic3r only purges
    // into one that exists. A project sliced without it (the CLI on a project saved before
    // the tower was generated) changes filament with nowhere to purge.
    if (m_config.belt_printer.value && m_config.enable_belt_purge_tower.value
        && m_config.print_sequence != PrintSequence::ByObject
        && ! m_config.spiral_mode.value && this->object_extruders().size() > 1 && ! this->has_belt_purge_tower()) {
        StringObjectException warningtemp;
        warningtemp.string     = L("The belt purge tower is enabled but the project has no purge tower object; "
                                   "filament changes will not be purged. Open the project in the application "
                                   "to generate the tower.");
        warningtemp.opt_key    = "enable_belt_purge_tower";
        warningtemp.is_warning = true;
        add_warning(warningtemp);
    }

    if (m_config.belt_printer.value && m_config.enable_belt_purge_tower.value) {
        const size_t prism_count = std::count_if(m_objects.begin(), m_objects.end(), [](const PrintObject *object) {
            return object->config().belt_purge_tower_object.value;
        });
        if (prism_count > 1)
            return {L("The project contains multiple managed belt purge towers. Reload the plate or toggle the belt purge tower off and on to regenerate it.")};
    }

    if (m_precise_z_height_overridden)
        // TRN "Precise Z height" is a print setting, "prime tower" the tower that purges the nozzle between filaments.
        warn(L("Precise Z height is not applied: with the prime tower, objects of different heights that use variable layer height have to share their layers."), "precise_z_height");
    else if (m_config.enable_prime_tower) {
        for (const PrintObject* object : m_objects) {
            if (object->config().precise_z_height.value) {
                warn(L("Enabling both precise Z height and the prime tower may cause slicing errors."), "precise_z_height");
                break;
            }
        }
    } else {
        if (m_config.enable_wrapping_detection)
            warn(L("A prime tower is required for clumping detection; otherwise, there may be flaws on the model."), "enable_prime_tower");
    }

    if (this->has_spiral_mode()) {
        size_t total_copies_count = 0;
        for (const PrintObject* object : m_objects)
            total_copies_count += object->instances().size();
        const char *spiral_opt_key = m_config.spiral_mode ? "spiral_mode" : "range_spiral_mode";
        // #4043
        if (total_copies_count > 1 && m_config.print_sequence != PrintSequence::ByObject)
            return {L("Please select \"By object\" print sequence to print multiple objects in spiral vase mode."), nullptr, spiral_opt_key};
        // A mixed (virtual) filament always resolves to multiple physical components, which
        // spiral vase cannot print.
        const auto &is_mixed = m_config.filament_is_mixed.values;
        if (m_config.spiral_mode) for (const PrintObject *object : m_objects) {
            std::vector<unsigned int> used_filament_ids;
            if (! append_painted_everywhere_extruders(object->config(), *object->model_object(), used_filament_ids))
                used_filament_ids = object->object_extruders();
            sort_remove_duplicates(used_filament_ids);
            if (used_filament_ids.size() > 1 ||
                std::any_of(used_filament_ids.begin(), used_filament_ids.end(), [&is_mixed](unsigned int filament_id) {
                    return filament_id < is_mixed.size() && is_mixed[filament_id];
                }))
                return {L("Spiral (vase) mode does not work when an object contains more than one material."), nullptr, "spiral_mode"};
            // Enabling spiral vase mode in the GUI resets these keys in the global config only, so an object,
            // part or height range can still override them. Layers with infill or more than one wall are
            // printed without spiralizing.
            for (const PrintRegion &region : object->all_regions()) {
                const PrintRegionConfig &cfg = region.config();
                const char *opt_key = cfg.sparse_infill_density.value > 0. ? "sparse_infill_density" :
                                      cfg.wall_loops.value > 1             ? "wall_loops" :
                                      cfg.top_shell_layers.value > 0       ? "top_shell_layers" : nullptr;
                if (opt_key != nullptr) {
                    // TRN %1% is the object name.
                    warn(Slic3r::format(_u8L("Spiral vase mode needs no sparse infill, one wall loop and no top shell layers, "
                                             "but the object %1% uses other values, so it will not print as a continuous spiral."),
                                        object->model_object()->name),
                         opt_key, object);
                    break;
                }
            }
        }
        if (!m_config.spiral_mode)
            if (StringObjectException err = validate_range_spiral_vase_regions(*this); !err.string.empty())
                return err;
    }

    for (const PrintObject *object : m_objects)
        for (const PrintRegion &region : object->all_regions()) {
            const PrintRegionConfig &cfg = region.config();
            if (cfg.sparse_infill_strategy.value == InfillStrategy::Crossing && cfg.fill_multiline.value > 3 &&
                has_infill_strategy(cfg.sparse_infill_pattern.value) && cfg.sparse_infill_density.value > 0. &&
                cfg.sparse_infill_density.value < 100.) {
                // TRN %1% is the object name.
                warn(Slic3r::format(_u8L("The sparse infill of the object %1% uses the Crossing strategy with more than 3 lines. "
                                         "Its walls overlap over a large area at every crossing, which can over-extrude there "
                                         "and make the nozzle scrape the infill. Use the Non-crossing strategy or fewer lines."),
                                    object->model_object()->name),
                     "sparse_infill_strategy", object);
                break;
            }
        }

    // Cache of layer height profiles for checking:
    // 1) Whether all layers are synchronized if printing with wipe tower and / or unsynchronized supports.
    // 2) Whether layer height is constant for Organic supports.
    // 3) Whether build volume Z is not violated.
    std::vector<std::vector<coordf_t>> layer_height_profiles;
    auto layer_height_profile = [this, &layer_height_profiles](const size_t print_object_idx) -> const std::vector<coordf_t>& {
        const PrintObject       &print_object = *m_objects[print_object_idx];
        if (layer_height_profiles.empty())
            layer_height_profiles.assign(m_objects.size(), std::vector<coordf_t>());
        std::vector<coordf_t>   &profile      = layer_height_profiles[print_object_idx];
        if (profile.empty())
            PrintObject::update_layer_height_profile(*print_object.model_object(), print_object.slicing_parameters(), profile);
        return profile;
    };

    // Checks that the print does not exceed the max print height.
    // For belt printers the slicing-frame Z spans the sheared X-length and
    // is not comparable to printable_height (which is gantry clearance in the
    // build-volume frame).  Compare against the model's pre-shear Z instead,
    // mirroring the bbox computed in PrintObject::update_slicing_parameters.
    // The machine-frame transform only changes how that height is written to
    // G-code, not how much room there is under the gantry.
    const bool belt_printer = this->config().belt_printer.value;
    const double shrinkage_compensation_z = this->shrinkage_compensation().z();
    for (size_t print_object_idx = 0; print_object_idx < m_objects.size(); ++ print_object_idx) {
        const PrintObject &print_object = *m_objects[print_object_idx];

        double effective_max_z       = 0;
        bool   last_layer_below_max  = false;
        bool   have_height           = false;

        if (belt_printer) {
            const double raw_z = print_object.model_object()->max_z();
            effective_max_z = raw_z;
            have_height     = raw_z > 0;
        } else {
            //FIXME It is quite expensive to generate object layers just to get the print height!
            auto layers = generate_object_layers(print_object.slicing_parameters(), layer_height_profile(print_object_idx), print_object.precise_z_height());
            if (!layers.empty()) {
                // The object layers start above the raft.
                const double raft_z  = print_object.slicing_parameters().object_print_z_min;
                effective_max_z      = raft_z + layers.back();
                last_layer_below_max = layers.size() >= 2 &&
                    raft_z + 0.5 * (layers[layers.size() - 2] + layers.back()) <= this->config().printable_height + EPSILON;
                have_height          = true;
            }
        }

        if (!have_height)
            continue;

        // The layers of a regular printer already carry the Z shrinkage compensation, the belt height does not.
        const double compensated_max_z   = belt_printer ? effective_max_z * shrinkage_compensation_z : effective_max_z;
        const double uncompensated_max_z = belt_printer ? effective_max_z : print_object.slicing_parameters().object_print_z_uncompensated_max;
        if (shrinkage_compensation_z != 1. && compensated_max_z > this->config().printable_height + EPSILON &&
            uncompensated_max_z <= this->config().printable_height + EPSILON) {
            // The object exceeds the maximum build volume height because of shrinkage compensation.
            return StringObjectException{
                Slic3r::format(_u8L("While the object %1% itself fits the build volume, it exceeds the maximum build volume height because of material shrinkage compensation."), print_object.model_object()->name),
                print_object.model_object(),
                ""
            };
        } else if (compensated_max_z > this->config().printable_height + EPSILON) {
            return StringObjectException{
                last_layer_below_max ?
                Slic3r::format(_u8L("While the object %1% itself fits the build volume, its last layer exceeds the maximum build volume height."), print_object.model_object()->name) +
                " " + _u8L("You might want to reduce the size of your model or change current print settings and retry.") :
                Slic3r::format(_u8L("The object %1% exceeds the maximum build volume height."), print_object.model_object()->name),
                print_object.model_object(),
                ""
            };
        }
    }

    // Custom layering is not allowed for tree supports as of now.
    for (size_t print_object_idx = 0; print_object_idx < m_objects.size(); ++ print_object_idx)
        if (const PrintObject &print_object = *m_objects[print_object_idx];
            print_object.has_support_material() && is_tree(print_object.config().support_type.value) && (print_object.config().support_style.value == smsTreeOrganic || 
                // Orca: use organic as default
                print_object.config().support_style.value == smsDefault) &&
            print_object.model_object()->has_custom_layering()) {
            if (const std::vector<coordf_t> &layers = layer_height_profile(print_object_idx); ! layers.empty())
                if (! check_object_layers_fixed(print_object.slicing_parameters(), layers))
                    return {_u8L("Variable layer height is not supported with Organic supports.") };
        }

    // The brim filament is a physical tool. The GUI hides mixed slots from the option; this guards loaded projects and the CLI.
    for (const PrintObject *object : m_objects)
        if (const int brim_filament = object->config().brim_filament_id.value; brim_filament > 0 &&
            size_t(brim_filament - 1) < m_config.filament_is_mixed.values.size() && m_config.filament_is_mixed.values[brim_filament - 1])
            return { L("The brim filament cannot be a mixed filament."), object, "brim_filament_id" };

    if ((this->has_wipe_tower() || this->has_belt_purge_tower()) && ! m_objects.empty()) {
        // Orca: wipe_tower_filament (issue #10971) is inserted into the tool order after
        // resolve_mixed_filaments has expanded every mixed (virtual) slot, so a mixed slot here
        // would reach the G-code as a tool change to a slot no nozzle carries. The GUI hides
        // mixed slots from the option; this guards loaded projects and the CLI.
        if (this->has_wipe_tower() && m_config.wipe_tower_filament > 0) {
            const auto  &is_mixed = m_config.filament_is_mixed.values;
            const size_t wipe_idx = size_t(m_config.wipe_tower_filament - 1);
            if (wipe_idx < is_mixed.size() && is_mixed[wipe_idx])
                return { L("The wipe tower filament cannot be a mixed filament."), nullptr, "wipe_tower_filament" };
        }

        // Make sure all extruders use same diameter filament and have the same nozzle diameter
        // EPSILON comparison is used for nozzles and 10 % tolerance is used for filaments
        double first_nozzle_diam = m_config.nozzle_diameter.get_at(extruders.front());
        double first_filament_diam = m_config.filament_diameter.get_at(extruders.front());
        for (const auto& extruder_idx : extruders) {
            double nozzle_diam = m_config.nozzle_diameter.get_at(extruder_idx);
            double filament_diam = m_config.filament_diameter.get_at(extruder_idx);
            if (nozzle_diam - EPSILON > first_nozzle_diam || nozzle_diam + EPSILON < first_nozzle_diam
                || std::abs((filament_diam - first_filament_diam) / first_filament_diam) > 0.1) {
                // return { L("Different nozzle diameters and different filament diameters may not work well when prime tower is enabled. It's very experimental, please proceed with caucious.") };
                    warn(L("Different nozzle diameters and different filament diameters may not work well when the prime tower is enabled. It's very experimental, so please proceed with caution."), "nozzle_diameter");
                    break;
                }
        }

        // The following two constraints come from the classic wipe tower G-code
        // generator; purging into the belt purge prism uses normal object
        // extrusions and does not need them.
        if (this->has_wipe_tower()) {
            if (! m_config.use_relative_e_distances)
                return { L("The Wipe Tower is currently only supported with the relative extruder addressing (use_relative_e_distances=1).") };

            if (m_config.ooze_prevention && m_config.single_extruder_multi_material)
                return {L("Ooze prevention is only supported with the wipe tower when 'single_extruder_multi_material' is off.")};
        }

#if 0
        if (m_config.gcode_flavor != gcfRepRapSprinter && m_config.gcode_flavor != gcfRepRapFirmware &&
            m_config.gcode_flavor != gcfRepetier && m_config.gcode_flavor != gcfMarlinLegacy && m_config.gcode_flavor != gcfMarlinFirmware)
            return { L("The prime tower is currently only supported for the Marlin, RepRap/Sprinter, RepRapFirmware and Repetier G-code flavors.")};

        if ((m_config.print_sequence == PrintSequence::ByObject) && extruders.size() > 1)
            return { L("A prime tower is not supported in \u201cBy object\u201d print."), nullptr, "enable_prime_tower" };

        // BBS: When prime tower is on, object layer and support layer must be aligned. So support gap should be multiple of object layer height.
        for (size_t i = 0; i < m_objects.size(); i++) {
            const PrintObject* object = m_objects[i];
            const SlicingParameters& slicing_params = object->slicing_parameters();
            if (object->config().adaptive_layer_height) {
                return  { L("A prime tower is not supported when adaptive layer height is on. It requires that all objects have the same layer height."), object, "adaptive_layer_height" };
            }

            if (!object->config().enable_support)
                continue;

            double gap_layers = slicing_params.gap_object_support / slicing_params.layer_height;
            if (gap_layers - (int)gap_layers > EPSILON) {
                return {L("A prime tower requires any \u201csupport gap\u201d to be a multiple of layer height."), object};
            }
        }
#endif

        // Orca: the objects only have to share their layers when the tower is printed. When that depends on
        // the support slicing generates, _make_wipe_tower() checks it once the tool changes are known.
        if (m_objects.size() > 1 && (this->has_belt_purge_tower() || this->wipe_tower_certain_before_slicing()))
            if (StringObjectException error = this->validate_wipe_tower_layering(); ! error.string.empty())
                return error;
    }

	{
		// Find the smallest used nozzle diameter and the number of unique nozzle diameters.
		double min_nozzle_diameter = std::numeric_limits<double>::max();
		double max_nozzle_diameter = 0;
		for (unsigned int extruder_id : extruders) {
			double dmr = m_config.nozzle_diameter.get_at(extruder_id);
			min_nozzle_diameter = std::min(min_nozzle_diameter, dmr);
			max_nozzle_diameter = std::max(max_nozzle_diameter, dmr);
		}

        // BBS: remove L()
#if 0
        // We currently allow one to assign extruders with a higher index than the number
        // of physical extruders the machine is equipped with, as the Printer::apply() clamps them.
        unsigned int total_extruders_count = m_config.nozzle_diameter.size();
        for (const auto& extruder_idx : extruders)
            if ( extruder_idx >= total_extruders_count )
                return {L("One or more object were assigned an extruder that the printer does not have.")};
#endif

        auto validate_extrusion_width = [min_nozzle_diameter, max_nozzle_diameter](const ConfigBase &config, const char *opt_key, double layer_height, std::string &err_msg) -> bool {
            double extrusion_width_min = config.get_abs_value(opt_key, min_nozzle_diameter);
            double extrusion_width_max = config.get_abs_value(opt_key, max_nozzle_diameter);
            if (extrusion_width_min == 0) {
                // Default "auto-generated" extrusion width is always valid.
            } else if (extrusion_width_min <= layer_height) {
                    err_msg = L("Line width too small");
                    return false;
                } else if (extrusion_width_max > max_nozzle_diameter * MAX_LINE_WIDTH_MULTIPLIER) {
                err_msg = L("Line width too large");
				return false;
			}
			return true;
		};
        for (PrintObject *object : m_objects) {
            if (object->has_support_material()) {
                // BBS: remove useless logics and L()
#if 0
				if ((object->config().support_filament == 0 || object->config().support_interface_filament == 0) && max_nozzle_diameter - min_nozzle_diameter > EPSILON) {
                    // The object has some form of support and either support_filament or support_interface_filament
                    // will be printed with the current tool without a forced tool change. Play safe, assert that all object nozzles
                    // are of the same diameter.
                    return {L("Printing with multiple extruders of differing nozzle diameters. "
                           "If support is to be printed with the current filament (support_filament == 0 or support_interface_filament == 0), "
                           "all nozzles have to be of the same diameter."), object, "support_filament"};
                }
#endif

                // BBS
#if 0
                if (this->has_wipe_tower() && object->config().independent_support_layer_height) {
                    return {L("A prime tower requires that support has the same layer height as the object."), object, "support_filament"};
                }
#endif

                // Prusa: Fixing crashes with invalid tip diameter or branch diameter
                // https://github.com/prusa3d/PrusaSlicer/commit/96b3ae85013ac363cd1c3e98ec6b7938aeacf46d
                if (is_tree(object->config().support_type.value)) {
                    if (object->config().support_style == smsTreeOrganic ||
                        // Orca: use organic as default
                        object->config().support_style == smsDefault) {

                        // Orca: check the support wall count and the base pattern
                        if (object->config().tree_support_wall_count > 1 &&
                            object->config().support_base_pattern != SupportMaterialPattern::smpNone &&
                            object->config().support_base_pattern != SupportMaterialPattern::smpDefault)
                            warn(L("For Organic supports, two walls are supported only with the Hollow/Default base pattern."), "support_base_pattern");

                        // Orca: check if the Lightning base pattern selected
                        if (object->config().support_base_pattern == SupportMaterialPattern::smpLightning)
                            warn(L("The Lightning base pattern is not supported by this support type; Rectilinear will be used instead."), "support_base_pattern");

                        float extrusion_width = std::min(
                            support_material_flow(object).width(),
                            support_material_interface_flow(object).width());
                        if (object->config().tree_support_tip_diameter < extrusion_width - EPSILON)
                            return { L("Organic support tree tip diameter must not be smaller than support material extrusion width."), object, "tree_support_tip_diameter" };
                        if (object->config().tree_support_branch_diameter_organic < 2. * extrusion_width - EPSILON)
                            return { L("Organic support branch diameter must not be smaller than 2x support material extrusion width."), object, "tree_support_branch_diameter_organic" };
                        if (object->config().tree_support_branch_diameter_organic < object->config().tree_support_tip_diameter)
                            return { L("Organic support branch diameter must not be smaller than support tree tip diameter."), object, "tree_support_branch_diameter_organic" };
                    }
                } else if (object->config().support_base_pattern == SupportMaterialPattern::smpLightning) {
                    // Orca: check if the Lightning base pattern selected
                    warn(L("The Lightning base pattern is not supported by this support type; Rectilinear will be used instead."), "support_base_pattern");
                } else if (object->config().support_base_pattern == SupportMaterialPattern::smpNone) {
                    // Orca: check if the Hollow base pattern selected
                    warn(L("The Hollow base pattern is not supported by this support type; Rectilinear will be used instead."), "support_base_pattern");
                }
            }

            // Do we have custom support data that would not be used?
            // Notify the user in that case.
            if (! object->has_support()) {
                for (const ModelVolume* mv : object->model_object()->volumes) {
                    bool has_enforcers = mv->is_support_enforcer() ||
                        (mv->is_model_part() && mv->supported_facets.has_facets(*mv, EnforcerBlockerType::ENFORCER));
                    if (has_enforcers) {
                        warn(L("Support enforcers are used but support is not enabled. Please enable support."), "", object);
                        break;
                    }
                }
            }

            double initial_layer_print_height = m_config.initial_layer_print_height.value;
            double first_layer_min_nozzle_diameter;
            if (object->has_raft()) {
                // if we have raft layers, only support material extruder is used on first layer
                size_t first_layer_extruder = object->config().raft_layers == 1
                    ? object->config().support_interface_filament-1
                    : object->config().support_filament-1;
                first_layer_min_nozzle_diameter = (first_layer_extruder == size_t(-1)) ?
                    min_nozzle_diameter :
                    m_config.nozzle_diameter.get_at(first_layer_extruder);
            } else {
                // if we don't have raft layers, any nozzle diameter is potentially used in first layer
                first_layer_min_nozzle_diameter = min_nozzle_diameter;
            }
            if (initial_layer_print_height > first_layer_min_nozzle_diameter)
                return {L("Layer height cannot exceed nozzle diameter."), object, "initial_layer_print_height"};

            // validate layer_height
            double layer_height = object->config().layer_height.value;
            if (layer_height > min_nozzle_diameter)
                return {L("Layer height cannot exceed nozzle diameter."), object, "layer_height"};

            // Validate extrusion widths.
            std::string err_msg;
            if (!validate_extrusion_width(object->config(), "line_width", layer_height, err_msg))
            	return {err_msg, object, "line_width"};
            if (object->has_support() || object->has_raft()) {
                if (!validate_extrusion_width(object->config(), "support_line_width", layer_height, err_msg))
                    return {err_msg, object, "support_line_width"};
            }
            for (const char *opt_key : { "inner_wall_line_width", "outer_wall_line_width", "sparse_infill_line_width", "internal_solid_infill_line_width", "top_surface_line_width"})
				for (const PrintRegion &region : object->all_regions())
                    if (!validate_extrusion_width(region.config(), opt_key, layer_height, err_msg))
		            	return  {err_msg, object, opt_key};
            // Only the Locked Zag sparse infill prints skin and skeleton lines.
            for (const PrintRegion &region : object->all_regions())
                if (region.config().sparse_infill_pattern == ipLockedZag)
                    for (const char *opt_key : { "skin_infill_line_width", "skeleton_infill_line_width" })
                        if (!validate_extrusion_width(region.config(), opt_key, layer_height, err_msg))
                            return {err_msg, object, opt_key};

            const bool allow_thin_bridge_width = object->config().thick_bridges && object->config().thick_internal_bridges;
            for (const PrintRegion &region : object->all_regions()) {
                const auto &bridge_width_opt = region.config().bridge_line_width;
                for (FlowRole bridge_role : { frPerimeter, frInfill, frSolidInfill, frTopSolidInfill }) {
                    const double nozzle_diameter = nozzle_diameter_for_filament(m_config, region.extruder(bridge_role), this->is_BBL_printer());
                    const double bridge_width    = bridge_width_opt.get_abs_value(nozzle_diameter);
                    if (bridge_width <= 0.)
                        continue;
                    if (bridge_width > nozzle_diameter) {
                        err_msg = L("Bridge line width must not exceed nozzle diameter");
                        return { err_msg, object, "bridge_line_width" };
                    }
                    // A bridge as wide as the layer is tall is a round strand, the same as a thick bridge.
                    if (!allow_thin_bridge_width && bridge_width < layer_height) {
                        err_msg = L("Line width too small");
                        return { err_msg, object, "bridge_line_width" };
                    }
                }
            }
        }
    }

    // Orca: G92 E0 is not supported when using absolute extruder addressing
    // This check is modified from PrusaSlicer, the original author is Vojtech Bubnik
    // Orca: case‑sensitive match for exactly "G92 E0" (uppercase G and E only) 
    // because gcode is case sensitive and G92 e0 satisfies the regex but causes a slicing error
    // https://github.com/OrcaSlicer/OrcaSlicer/issues/13927

	    // Matches any case of "G92 E0" (original pattern)
    static const boost::regex regex_g92e0 {
        "^[ \\t]*[gG]92[ \\t]*[eE](0(\\.0*)?|\\.0+)[ \\t]*(;.*)?$"
    };
    // Matches only the exact uppercase "G92 E0"
    static const boost::regex regex_g92e0_correct {
        "^[ \\t]*G92[ \\t]*E(0(\\.0*)?|\\.0+)[ \\t]*(;.*)?$"
    };

    const bool before_has_g92_any = boost::regex_search(
        m_config.before_layer_change_gcode.value, regex_g92e0);
    const bool layer_has_g92_any  = boost::regex_search(
        m_config.layer_change_gcode.value, regex_g92e0);

    if (m_config.use_relative_e_distances) {
        // Relative mode: "G92 E0" is required to reset extruder position.
        const bool before_has_g92_exact = boost::regex_search(
            m_config.before_layer_change_gcode.value, regex_g92e0_correct);
        const bool layer_has_g92_exact  = boost::regex_search(
            m_config.layer_change_gcode.value, regex_g92e0_correct);

        // Wrong case found?
        if (before_has_g92_any && !before_has_g92_exact)
            return {L("\"G92 E0\" was found in before_layer_change_gcode, but the G or E are not uppercase. "
                      "Please change them to the exact uppercase \"G92 E0\"."),
                    nullptr, "before_layer_change_gcode"};
        if (layer_has_g92_any && !layer_has_g92_exact)
            return {L("\"G92 E0\" was found in layer_change_gcode, but the G or E are not uppercase. "
                      "Please change them to the exact uppercase \"G92 E0\"."),
                    nullptr, "layer_change_gcode"};

        // Only Marlin flavours need the reset; BBL printers do not.
        if ((m_config.gcode_flavor == gcfMarlinLegacy || m_config.gcode_flavor == gcfMarlinFirmware) &&
            !is_BBL_printer() &&
            !before_has_g92_exact && !layer_has_g92_exact)
            return {L("Relative extruder addressing requires resetting the extruder position at each layer to "
                      "prevent loss of floating point accuracy. Add \"G92 E0\" to layer_gcode."),
                    nullptr, "before_layer_change_gcode"};
    } else {
        // Absolute mode: any occurrence of "G92 E0" is incompatible.
        if (before_has_g92_any)
            return {L("\"G92 E0\" was found in before_layer_change_gcode, which is incompatible with absolute extruder "
                      "addressing."),
                    nullptr, "before_layer_change_gcode"};
        if (layer_has_g92_any)
            return {L("\"G92 E0\" was found in layer_change_gcode, which is incompatible with absolute extruder "
                      "addressing."),
                    nullptr, "layer_change_gcode"};
	}

    const ConfigOptionDef* bed_type_def = print_config_def.get("curr_bed_type");
    assert(bed_type_def != nullptr);

    // ORCA: a bed temperature of 0 marks the plate type as unsupported, but other printers also use it for an unheated bed
    if (is_BBL_printer() || m_config.support_multi_bed_types.value) {
	    const t_config_enum_values* bed_type_keys_map = bed_type_def->enum_keys_map;
	    const ConfigOptionInts* bed_temp_opt = m_config.option<ConfigOptionInts>(get_bed_temp_key(m_config.curr_bed_type));
	    for (unsigned int extruder_id : extruders) {
	        int curr_bed_temp = bed_temp_opt->get_at(extruder_id);
	        if (curr_bed_temp == 0 && bed_type_keys_map != nullptr) {
	            std::string bed_type_name;
	            for (auto item : *bed_type_keys_map) {
	                if (item.second == m_config.curr_bed_type) {
	                    bed_type_name = item.first;
	                    break;
	                }
	            }

	            StringObjectException except;
	            except.string = Slic3r::format(L("Plate %d: %s does not support filament %s"), this->get_plate_index() + 1, L(bed_type_name), extruder_id + 1);
	            except.string += "\n";
	            except.type   = STRING_EXCEPT_FILAMENT_NOT_MATCH_BED_TYPE;
	            except.params.push_back(std::to_string(this->get_plate_index() + 1));
	            except.params.push_back(L(bed_type_name));
	            except.params.push_back(std::to_string(extruder_id+1));
	            except.object = nullptr;
	            if (is_BBL_printer())
	                return except;
	            add_warning(std::move(except));
	        }
	    }
    }

    // check if print speed/accel/jerk is higher than the maximum speed of the printer
    if (warnings) {
        // The motion-ability checks are mutually exclusive (gated on warning_key), so collect the
        // single one that fires into a local and push it once - separate from the precise-wall and
        // shrinkage warnings below.
        StringObjectException motion_warning;
        try {
            auto check_extruder = [&](const int extruder_id) {
                auto check_motion_ability_object_setting = [&](const std::vector<std::string>& keys_to_check, double limit) -> std::string {
                    std::string warning_key;
                    for (const auto& key : keys_to_check) {
                        if (m_default_object_config.get_abs_value_at(key, extruder_id) > limit) {
                            warning_key = key;
                            break;
                        }
                    }
                    return warning_key;
                };
                auto check_motion_ability_region_setting = [&](const std::vector<std::string>& keys_to_check, double limit) -> std::string {
                    std::string warning_key;
                    for (const auto& key : keys_to_check) {
                        if (m_default_region_config.get_abs_value_at(key, extruder_id) > limit) {
                            warning_key = key;
                            break;
                        }
                    }
                    return warning_key;
                };
                std::string warning_key;

                const auto max_junction_deviation = m_config.machine_max_junction_deviation.values[0]; // TODO: fix this
                const bool ignore_jerk_validation = m_config.gcode_flavor == gcfMarlinFirmware && max_junction_deviation > 0;

                // check jerk
                if (!ignore_jerk_validation) {
                    if (m_default_object_config.default_jerk.get_at(extruder_id) == 1 || m_default_object_config.outer_wall_jerk.get_at(extruder_id) == 1 ||
                        m_default_object_config.inner_wall_jerk.get_at(extruder_id) == 1) {
                       motion_warning.string = L("Setting the jerk speed too low could lead to artifacts on curved surfaces");
                       if (m_default_object_config.outer_wall_jerk.get_at(extruder_id) == 1)
                            warning_key = "outer_wall_jerk";
                       else if (m_default_object_config.inner_wall_jerk.get_at(extruder_id) == 1)
                            warning_key = "inner_wall_jerk";
                       else
                            warning_key = "default_jerk";

                       motion_warning.opt_key = warning_key;
                    }

                    if (warning_key.empty() && m_default_object_config.default_jerk.get_at(extruder_id) > 0) {
                       std::vector<std::string> jerk_to_check = {"default_jerk",     "outer_wall_jerk",    "inner_wall_jerk", "infill_jerk",
                                                                 "top_surface_jerk", "initial_layer_jerk", "travel_jerk"};
                       const auto               max_jerk = std::min(m_config.machine_max_jerk_x.values[0], m_config.machine_max_jerk_y.values[0]);
                       warning_key.clear();
                       warning_key = check_motion_ability_object_setting(jerk_to_check, max_jerk);
                       if (!warning_key.empty()) {
                            motion_warning.string = L(
                                "The jerk setting exceeds the printer's maximum jerk (machine_max_jerk_x/machine_max_jerk_y).\n"
                                "Orca will automatically cap the jerk speed to ensure it doesn't surpass the printer's capabilities.\n"
                                "You can adjust the maximum jerk setting in your printer's configuration to get higher speeds.");
                            motion_warning.opt_key = warning_key;
                       }
                    }
                }

                // Check junction deviation
                // Orca: Only marlin FW supports max junction deviation. Dont display warning if firmware is not supporting it.
                const bool support_max_junction_deviation = ( m_config.gcode_flavor == gcfMarlinFirmware);
                if (warning_key.empty() && m_default_object_config.default_junction_deviation.get_at(extruder_id) > max_junction_deviation && support_max_junction_deviation) {
                    motion_warning.string  = L( "Junction deviation setting exceeds the printer's maximum value (machine_max_junction_deviation).\n"
                                          "Orca will automatically cap the junction deviation to ensure it doesn't surpass the printer's capabilities.\n"
                                          "You can adjust the machine_max_junction_deviation value in your printer's configuration to get higher limits.");
                    motion_warning.opt_key = "default_junction_deviation";
                }
                
                // check acceleration
                const auto max_accel = m_config.machine_max_acceleration_extruding.values[0];
                if (warning_key.empty() && m_default_object_config.default_acceleration.get_at(extruder_id) > 0 && max_accel > 0) {
                   const bool support_travel_acc = (m_config.gcode_flavor == gcfRepetier || m_config.gcode_flavor == gcfMarlinFirmware ||
                                                    m_config.gcode_flavor == gcfRepRapFirmware);

                   std::vector<std::string> accel_to_check;
                   if (!support_travel_acc)
                        accel_to_check = {
                            "default_acceleration",
                            "inner_wall_acceleration",
                            "outer_wall_acceleration",
                            "bridge_acceleration",
                            "initial_layer_acceleration",
                            "sparse_infill_acceleration",
                            "internal_solid_infill_acceleration",
                            "top_surface_acceleration",
                            "travel_acceleration",
                        };
                   else
                        accel_to_check = {
                            "default_acceleration",
                            "inner_wall_acceleration",
                            "outer_wall_acceleration",
                            "bridge_acceleration",
                            "initial_layer_acceleration",
                            "sparse_infill_acceleration",
                            "internal_solid_infill_acceleration",
                            "top_surface_acceleration",
                        };
                   warning_key = check_motion_ability_object_setting(accel_to_check, max_accel);
                   if (!warning_key.empty()) {
                        motion_warning.string  = L("The acceleration setting exceeds the printer's maximum acceleration "
                                              "(machine_max_acceleration_extruding).\nOrca will "
                                              "automatically cap the acceleration speed to ensure it doesn't surpass the printer's "
                                              "capabilities.\nYou can adjust the "
                                              "machine_max_acceleration_extruding value in your printer's configuration to get higher speeds.");
                        motion_warning.opt_key = warning_key;
                   }
                   if (support_travel_acc) {
                        const auto max_travel = m_config.machine_max_acceleration_travel.values[0];
                        if (max_travel > 0) {
                            accel_to_check = {
                                "travel_acceleration",
                            };
                            warning_key = check_motion_ability_object_setting(accel_to_check, max_travel);
                            if (!warning_key.empty()) {
                                motion_warning.string = L(
                                    "The travel acceleration setting exceeds the printer's maximum travel acceleration "
                                    "(machine_max_acceleration_travel).\nOrca will "
                                    "automatically cap the travel acceleration speed to ensure it doesn't surpass the printer's "
                                    "capabilities.\nYou can adjust the "
                                    "machine_max_acceleration_travel value in your printer's configuration to get higher speeds.");
                                motion_warning.opt_key = warning_key;
                            }
                        }
                   }
                }

                // check speed
                // Orca: disable the speed check for now as we don't cap the speed
                // if (warning_key.empty()) {
                //    auto       speed_to_check = {"inner_wall_speed",  "outer_wall_speed", "sparse_infill_speed",   "internal_solid_infill_speed",
                //                                 "top_surface_speed", "bridge_speed",     "internal_bridge_speed", "gap_infill_speed"};
                //    const auto max_speed      = std::min(m_config.machine_max_speed_x.values[0], m_config.machine_max_speed_y.values[0]);
                //    warning_key.clear();
                //    warning_key = check_motion_ability_region_setting(speed_to_check, max_speed);
                //    if (warning_key.empty() && m_config.travel_speed > max_speed)
                //         warning_key = "travel_speed";
                //    if (!warning_key.empty()) {
                //         motion_warning.string = L(
                //             "The speed setting exceeds the printer's maximum speed (machine_max_speed_x/machine_max_speed_y).\nOrca will "
                //             "automatically cap the print speed to ensure it doesn't surpass the printer's capabilities.\nYou can adjust the "
                //             "maximum speed setting in your printer's configuration to get higher speeds.");
                //         motion_warning.opt_key = warning_key;
                //    }
                // }
            };
            check_extruder(0); // TODO: check used extruder variants

            // check wall sequence and precise outer wall
            if (m_default_region_config.precise_outer_wall && m_default_region_config.wall_sequence != WallSequence::InnerOuter)
                warn(L("The precise wall option will be ignored for outer-inner or inner-outer-inner wall sequences."), "precise_outer_wall");

            // check adaptive pressure advance model of every extruder variant column of the used filaments
            const std::vector<int> &self_index = m_config.filament_self_index.values;
            const size_t pa_columns = std::max(m_config.adaptive_pressure_advance_model.size(), size_t(extruders.back()) + 1);
            for (size_t column = 0; column < pa_columns; ++column) {
                // filament_self_index maps a column to its filament once the filament arrays hold one column per variant
                const unsigned int filament_id = self_index.size() == pa_columns ? self_index[column] - 1 : column;
                if (!std::binary_search(extruders.begin(), extruders.end(), filament_id))
                    continue;
                if (m_config.adaptive_pressure_advance.get_at(column) &&
                    m_config.enable_pressure_advance.get_at(column)) {

                    const std::string pa_model = m_config.adaptive_pressure_advance_model.get_at(column);
                    if (!AdaptivePAProcessor::adaptive_pa_model_has_measurements(pa_model)) {
                        warn(L("Adaptive pressure advance is enabled for one or more extruders, but no measurements have been entered in their Adaptive Pressure Advance model."),
                             "adaptive_pressure_advance_model");
                        break;
                    }
                    const std::string pa_error = AdaptivePAProcessor::validate_adaptive_pa_model(pa_model);
                    if (!pa_error.empty()) {
                        // TRN %1% is the filament number as shown in the filament list, starting from 1; %2% names the invalid line.
                        // one warning per filament, the notifications stack
                        warn(Slic3r::format(L("The Adaptive Pressure Advance model of filament %1% contains invalid values.\n%2%"), filament_id + 1, pa_error),
                             "adaptive_pressure_advance_model");
                    }
                }
            }

        } catch (std::exception& e) {
            BOOST_LOG_TRIVIAL(warning) << "Orca: validate motion ability failed: " << e.what() << std::endl;
        }
        if (!motion_warning.string.empty())
            add_warning(motion_warning);
    }
    if (!this->has_same_shrinkage_compensations())
        warn(L("Filament shrinkage will not be used because filament shrinkage for the used filaments does not match."));
    return {};
}

// BBS: map print object with its first layer's first extruder
std::map<ObjectID, unsigned int> getObjectExtruderMap(const Print& print) {
    std::map<ObjectID, unsigned int> objectExtruderMap;
    for (const PrintObject* object : print.objects()) {
        if (object->config().brim_filament_id.value > 0) {
            objectExtruderMap.insert(std::make_pair(object->id(), (unsigned int)object->config().brim_filament_id.value));
        }
        // BBS
        else if (object->object_first_layer_wall_extruders.empty()){
            unsigned int objectFirstLayerFirstExtruder = print.config().filament_diameter.size();
            auto firstLayerRegions = object->layers().front()->regions();
            if (!firstLayerRegions.empty()) {
                for (const LayerRegion* regionPtr : firstLayerRegions) {
                    if (regionPtr->has_extrusions())
                        objectFirstLayerFirstExtruder = std::min(objectFirstLayerFirstExtruder,
                          regionPtr->region().extruder(frExternalPerimeter));
                }
            }
            objectExtruderMap.insert(std::make_pair(object->id(), objectFirstLayerFirstExtruder));
        }
        else {
            objectExtruderMap.insert(std::make_pair(object->id(), object->object_first_layer_wall_extruders.front()));
        }
    }
    return objectExtruderMap;
}

// Slicing process, running at a background thread.
void Print::process(long long *time_cost_with_cache, bool use_cache)
{
    long long start_time = 0, end_time = 0;
    if (time_cost_with_cache)
        *time_cost_with_cache = 0;

    {
        const auto* sp = this->config().option<ConfigOptionStrings>("slicing_pipeline_plugin");
        m_pipeline_plugin_active = s_slicing_pipeline_hook_fn && sp && !sp->values.empty();
    }

    name_tbb_thread_pool_threads_set_locale();

    // IMEX firmware-managed zones: settle the emission-frame shift from the applied config
    // before anything runs. Zero for every printer that is not IMEX + firmware-managed.
    this->update_imex_slice_offset();

    //compute the PrintObject with the same geometries
    BOOST_LOG_TRIVIAL(info) << __FUNCTION__ << boost::format(": this=%1%, enter, use_cache=%2%, object size=%3%")%this%use_cache%m_objects.size();
    if (m_objects.empty())
        return;

    // Belt purge prism: _plan_belt_purge() (psWipeTower) truncates the prism's
    // layers and drops its unclaimed fills, stashing both so a replan can undo
    // them. The object steps below regenerate per-layer content over m_layers
    // ONLY, so if any of them is about to rerun the stashes must go back first;
    // otherwise truncated layers keep stale perimeters/fills and dropped fills
    // are re-inserted next to freshly generated ones. Every object-step
    // invalidation also invalidates psWipeTower, so "psWipeTower not done" is
    // exactly "some object step may rerun" -- and when it IS done nothing below
    // regenerates, and the plan's edits have to stay.
    if (!this->is_step_done(psWipeTower))
        for (PrintObject *obj : m_objects)
            obj->belt_undo_purge_plan();

    {
        LifecycleEventContext ctx;
        ctx.id = std::to_string(m_model.id().id);
        ctx.name = get_model_name();
        ctx.code = LifecycleEvtCode::Ok;
        ctx.cancellation_check = [this]() { return canceled(); };
        fire_lifecycle_event(LifecycleEvent::SliceStarted, ctx);
    }

    for (PrintObject *obj : m_objects)
        obj->clear_shared_object();

    //add the print_object share check logic
    auto is_print_object_the_same = [](const PrintObject* object1, const PrintObject* object2) -> bool{
        if (object1->trafo().matrix() != object2->trafo().matrix())
            return false;
        // Layers are stored relative to center_offset(), which comes from the first instance of each ModelObject, so it
        // can differ between objects with the same trafo. Sharing the layers would then print the object in the wrong place.
        if (object1->center_offset() != object2->center_offset())
            return false;
        const ModelObject* model_obj1 = object1->model_object();
        const ModelObject* model_obj2 = object2->model_object();
        if (model_obj1->volumes.size() != model_obj2->volumes.size())
            return false;
        bool has_extruder1 = model_obj1->config.has("extruder");
        bool has_extruder2 = model_obj2->config.has("extruder");
        if ((has_extruder1 != has_extruder2)
            || (has_extruder1 && model_obj1->config.extruder() != model_obj2->config.extruder()))
            return false;
        for (int index = 0; index < model_obj1->volumes.size(); index++) {
            const ModelVolume &model_volume1 = *model_obj1->volumes[index];
            const ModelVolume &model_volume2 = *model_obj2->volumes[index];
            if (model_volume1.type() != model_volume2.type())
                return false;
            if (model_volume1.mesh_ptr() != model_volume2.mesh_ptr())
                return false;
            if (!(model_volume1.get_transformation() == model_volume2.get_transformation()))
                return false;
            has_extruder1 = model_volume1.config.has("extruder");
            has_extruder2 = model_volume2.config.has("extruder");
            if ((has_extruder1 != has_extruder2)
                || (has_extruder1 && model_volume1.config.extruder() != model_volume2.config.extruder()))
                return false;
            if (!model_volume1.supported_facets.equals(model_volume2.supported_facets))
                return false;
            if (!model_volume1.seam_facets.equals(model_volume2.seam_facets))
                return false;
            if (!model_volume1.mmu_segmentation_facets.equals(model_volume2.mmu_segmentation_facets))
                return false;
            if (!model_volume1.fuzzy_skin_facets.equals(model_volume2.fuzzy_skin_facets))
                return false;
            if (!model_volume1.painted_modifier_facets.equals(model_volume2.painted_modifier_facets) ||
                model_volume1.painted_modifier_depth != model_volume2.painted_modifier_depth)
                return false;
            if (model_volume1.config.get() != model_volume2.config.get())
                return false;
        }
        //if (!object1->config().equals(object2->config()))
        //    return false;
        if (model_obj1->layer_height_profile.get() != model_obj2->layer_height_profile.get())
            return false;
        if (model_obj1->config.get() != model_obj2->config.get())
            return false;
        // Height range modifiers give the layers in their range other regions, so an object whose ranges differ
        // cannot take over the other object's layers.
        const t_layer_config_ranges &ranges1 = model_obj1->layer_config_ranges;
        const t_layer_config_ranges &ranges2 = model_obj2->layer_config_ranges;
        if (ranges1.size() != ranges2.size()
            || !std::equal(ranges1.begin(), ranges1.end(), ranges2.begin(), [](const auto &range1, const auto &range2) {
                   return range1.first == range2.first && range1.second.get() == range2.second.get();
               }))
            return false;
        return true;
    };
    int object_count = m_objects.size();
    std::set<PrintObject*> need_slicing_objects;
    std::set<PrintObject*> re_slicing_objects;
    // Belt global modes couple each object's bed position into its layer Z values,
    // so sharing layers between "identical" objects is wrong.
    bool belt_no_share = m_config.belt_printer.value;
    if (!use_cache) {
        for (int index = 0; index < object_count; index++)
        {
            PrintObject *obj =  m_objects[index];
            if (!belt_no_share) {
                for (PrintObject *slicing_obj : need_slicing_objects)
                {
                    if (is_print_object_the_same(obj, slicing_obj)) {
                        obj->set_shared_object(slicing_obj);
                        break;
                    }
                }
            }
            if (!obj->get_shared_object())
                need_slicing_objects.insert(obj);
        }
    }
    else {
        for (int index = 0; index < object_count; index++)
        {
            PrintObject *obj =  m_objects[index];
            if (obj->layer_count() > 0)
                need_slicing_objects.insert(obj);
        }
        for (int index = 0; index < object_count; index++)
        {
            PrintObject *obj =  m_objects[index];
            bool found_shared = false;
            if (need_slicing_objects.find(obj) == need_slicing_objects.end()) {
                if (!belt_no_share) {
                    for (PrintObject *slicing_obj : need_slicing_objects)
                    {
                        if (is_print_object_the_same(obj, slicing_obj)) {
                            obj->set_shared_object(slicing_obj);
                            found_shared = true;
                            break;
                        }
                    }
                }
                if (!found_shared) {
                    BOOST_LOG_TRIVIAL(warning) << boost::format("Also can not find the shared object, identify_id %1%, maybe shared object is skipped")%obj->model_object()->instances[0]->loaded_id;
                    //throw Slic3r::SlicingError("Cannot find the cached data.");
                    //don't report errot, set use_cache to false, and reslice these objects
                    need_slicing_objects.insert(obj);
                    re_slicing_objects.insert(obj);
                    //use_cache = false;
                }
            }
        }
    }

    BOOST_LOG_TRIVIAL(info) << __FUNCTION__ << boost::format(": total object counts %1% in current print, need to slice %2%")%m_objects.size()%need_slicing_objects.size();
    BOOST_LOG_TRIVIAL(info) << "Starting the slicing process." << log_memory_info();
    // Runs a step on the objects `needs` selects and `skip` on the others. A step of an object reads that object and
    // the print's configuration only, which the support step has always relied on, so the objects run the step
    // together: one after another, each object's serial parts and slowest layers kept most of the cores idle.
    // A slicing pipeline plugin runs its hook between the objects, so with one active they keep their order.
    // Nothing enforces that rule. In particular, the PrintObjects made from one ModelObject, one per distinct instance
    // transformation, share its ModelVolumes, whose lazily filled caches are not guarded: a step must not fill them
    // (ModelVolume::is_splittable() is the exception, under a lock).
    auto for_each_object_step = [this](auto &&needs, auto &&process, auto &&skip) {
        std::vector<PrintObject*> objects;
        for (PrintObject *obj : m_objects)
            if (! needs(obj))
                skip(obj);
            else if (m_pipeline_plugin_active)
                process(obj);
            else
                objects.push_back(obj);
        if (objects.size() == 1)
            process(objects.front());
        else if (objects.size() > 1)
            parallel_for_first_error(objects.size(), 1, [&process, &objects](size_t i) { process(objects[i]); });
    };
    if (!use_cache) {
        // Fire the SlicingPipeline hook for `obj` iff it just (re)computed `pstep` this pass.
        auto hook_after = [this](PrintObject* obj, bool was_done, PrintObjectStep pstep, SlicingPipelineStepPlugin sstep) {
            if (m_pipeline_plugin_active && !was_done && obj->is_step_done(pstep))
                run_pipeline_hook(sstep, obj);
        };
        auto needs_slicing = [&need_slicing_objects](PrintObject *obj) { return need_slicing_objects.count(obj) != 0; };

        // SlicingPipeline: dedicated slice loop so the Slice boundary is hookable before perimeters.
        for_each_object_step(needs_slicing, [&](PrintObject *obj) {
                const bool was_done = obj->is_step_done(posSlice);
                obj->slice();
                hook_after(obj, was_done, posSlice, SlicingPipelineStepPlugin::posSlice);
                // re-snapshot each layer's raw_slices AFTER the Slice hook ran, so the
                // plugin's mutation becomes the untyped baseline. Without this, a later
                // perimeter-only re-run (make_perimeters -> restore_untyped_slices) reverts
                // slices to the PRE-hook geometry while posSlice stays cached (the hook does
                // not re-fire), silently un-applying the mutation; raw_slices consumers
                // (sharp-tail support, ToolOrdering) also read this backup directly. Gated on
                // an active plugin AND a genuine (re)slice, so the inactive path is untouched
                // and re-backing-up an unmutated layer is a harmless identical copy.
                if (m_pipeline_plugin_active && !was_done && obj->is_step_done(posSlice))
                    for (Layer *layer : obj->layers())
                        layer->backup_untyped_slices();
            }, [](PrintObject *obj) {
                if (obj->set_started(posSlice)) obj->set_done(posSlice);   // shared/duplicate — no hook
            });
        for_each_object_step(needs_slicing, [&](PrintObject *obj) {
                const bool was_done = obj->is_step_done(posPerimeters);
                obj->make_perimeters();   // slice() inside is a no-op: posSlice already DONE
                hook_after(obj, was_done, posPerimeters, SlicingPipelineStepPlugin::posPerimeters);
            }, [](PrintObject *obj) {
                if (obj->set_started(posPerimeters)) obj->set_done(posPerimeters);
            });
        for_each_object_step(needs_slicing, [&](PrintObject *obj) {
                const bool was_done = obj->is_step_done(posEstimateCurledExtrusions);
                obj->estimate_curled_extrusions();
                hook_after(obj, was_done, posEstimateCurledExtrusions, SlicingPipelineStepPlugin::posEstimateCurledExtrusions);
            }, [](PrintObject *obj) {
                if (obj->set_started(posEstimateCurledExtrusions))
                    obj->set_done(posEstimateCurledExtrusions);
            });
        for_each_object_step(needs_slicing, [&](PrintObject *obj) {
                // split prepare_infill (fill-surface prep) from infill (make_fills) so a
                // plugin can mutate fill surfaces at the PrepareInfill seam and have make_fills
                // consume them (unlike the Infill seam, which fires after the fills are already
                // built). infill() re-invokes prepare_infill() as a no-op once posPrepareInfill
                // is DONE, so this is a mechanical split mirroring the slice/perimeters loop.
                const bool prepare_was_done = obj->is_step_done(posPrepareInfill);
                obj->prepare_infill();
                hook_after(obj, prepare_was_done, posPrepareInfill, SlicingPipelineStepPlugin::posPrepareInfill);
                const bool was_done = obj->is_step_done(posInfill);
                obj->infill();
                hook_after(obj, was_done, posInfill, SlicingPipelineStepPlugin::posInfill);
            }, [](PrintObject *obj) {
                if (obj->set_started(posPrepareInfill))
                    obj->set_done(posPrepareInfill);
                if (obj->set_started(posInfill))
                    obj->set_done(posInfill);
            });
        for_each_object_step(needs_slicing, [&](PrintObject *obj) {
                const bool was_done = obj->is_step_done(posIroning);
                obj->ironing();
                hook_after(obj, was_done, posIroning, SlicingPipelineStepPlugin::posIroning);
            }, [](PrintObject *obj) {
                if (obj->set_started(posIroning))
                    obj->set_done(posIroning);
            });

        // Z-Contouring
        for (PrintObject *obj : m_objects) {
            bool need_contouring = need_slicing_objects.count(obj) != 0 && obj->need_z_contouring();
            if (need_contouring) {
                const bool was_done = obj->is_step_done(posContouring);
                obj->contour_z();
                hook_after(obj, was_done, posContouring, SlicingPipelineStepPlugin::posContouring);
            } else {
                if (obj->set_started(posContouring))
                    obj->set_done(posContouring);
            }
        }

        // SlicingPipeline: support runs in the parallel block below; the hook must fire in a
        // sequential loop afterward. Snapshot per-object done-state just before the parallel_for.
        std::vector<char> sup_was_done(m_objects.size(), 1);
        if (m_pipeline_plugin_active)
            for (size_t i = 0; i < m_objects.size(); ++i)
                sup_was_done[i] = m_objects[i]->is_step_done(posSupportMaterial) ? 1 : 0;

        tbb::parallel_for(tbb::blocked_range<int>(0, int(m_objects.size())),
            [this, need_slicing_objects](const tbb::blocked_range<int>& range) {
                for (int i = range.begin(); i < range.end(); i++) {
                    PrintObject* obj = m_objects[i];
                    if (need_slicing_objects.count(obj) != 0) {
                        // The belt brim follows sequentially below.
                        obj->generate_support_material(false);
                    }
                    else {
                        if (obj->set_started(posSupportMaterial))
                            obj->set_done(posSupportMaterial);
                    }
                }
            }
        );
        // The belt brim keeps clear of every object's layers and support layers,
        // so it runs once no support step is rebuilding them any more.
        for (PrintObject *obj : m_objects)
            obj->generate_belt_brim();

        if (m_pipeline_plugin_active)
            for (size_t i = 0; i < m_objects.size(); ++i)
                if (need_slicing_objects.count(m_objects[i]) != 0 && !sup_was_done[i]
                    && m_objects[i]->is_step_done(posSupportMaterial))
                    run_pipeline_hook(SlicingPipelineStepPlugin::posSupportMaterial, m_objects[i]);

        for_each_object_step(needs_slicing, [&](PrintObject *obj) {
                const bool was_done = obj->is_step_done(posDetectOverhangsForLift);
                obj->detect_overhangs_for_lift();
                hook_after(obj, was_done, posDetectOverhangsForLift, SlicingPipelineStepPlugin::posDetectOverhangsForLift);
            }, [](PrintObject *obj) {
                if (obj->set_started(posDetectOverhangsForLift))
                    obj->set_done(posDetectOverhangsForLift);
            });
    }
    else {
        for (PrintObject *obj : m_objects) {
            if (re_slicing_objects.count(obj) == 0) {
                if (obj->set_started(posSlice))
                    obj->set_done(posSlice);
                if (obj->set_started(posPerimeters))
                    obj->set_done(posPerimeters);
                if (obj->set_started(posPrepareInfill))
                    obj->set_done(posPrepareInfill);
                if (obj->set_started(posInfill))
                    obj->set_done(posInfill);
                if (obj->set_started(posIroning))
                    obj->set_done(posIroning);
                if (obj->set_started(posContouring))
                    obj->set_done(posContouring);
                if (obj->set_started(posSupportMaterial))
                    obj->set_done(posSupportMaterial);
                if (obj->set_started(posDetectOverhangsForLift))
                    obj->set_done(posDetectOverhangsForLift);
            }
            else {
                obj->make_perimeters();
                obj->infill();
                obj->ironing();
                obj->generate_support_material();
                obj->detect_overhangs_for_lift();
                obj->estimate_curled_extrusions();
            }
        }
    }

    for (PrintObject *obj : m_objects)
    {
        if (need_slicing_objects.count(obj) == 0) {
            obj->copy_layers_from_shared_object();
            obj->copy_layers_overhang_from_shared_object();
        }
    }



    if (this->set_started(psWipeTower)) {
        {
            std::vector<std::set<int>> geometric_unprintables(m_config.nozzle_diameter.size());
            for (PrintObject* obj : m_objects) {
                std::vector<std::set<int>> obj_geometric_unprintables = obj->detect_extruder_geometric_unprintables();
                for (size_t idx = 0; idx < obj_geometric_unprintables.size(); ++idx) {
                    if (idx < geometric_unprintables.size()) {
                        geometric_unprintables[idx].insert(obj_geometric_unprintables[idx].begin(), obj_geometric_unprintables[idx].end());
                    }
                }
            }
            this->set_geometric_unprintable_filaments(geometric_unprintables);
        }

        m_wipe_tower_data.clear();
        m_tool_ordering.clear();
        // Orca: _make_wipe_tower() sets it up only for a tower it generates, so none is left from an earlier
        // slicing of the plate, nor uninitialized when the plate turns out to change no filament.
        m_fake_wipe_tower = FakeWipeTower();
        if (this->has_belt_purge_tower() && this->config().print_sequence != PrintSequence::ByObject) {
            this->_plan_belt_purge();
        }
        else if (this->has_wipe_tower()) {
            this->_make_wipe_tower();
        }
        else if (this->config().print_sequence != PrintSequence::ByObject) {
            // Initialize the tool ordering, so it could be used by the G-code preview slider for planning tool changes and filament switches.
            m_tool_ordering = ToolOrdering(*this, -1, false);
            m_tool_ordering.sort_and_build_data(*this, -1, false);
            if (m_tool_ordering.empty() || m_tool_ordering.last_extruder() == unsigned(-1))
                throw Slic3r::SlicingError(L("The print is empty. The model is not printable with current print settings."));

        }
        this->set_done(psWipeTower);
        if (m_pipeline_plugin_active) run_pipeline_hook(SlicingPipelineStepPlugin::psWipeTower, nullptr);
    }

    if (this->has_wipe_tower()) {
        m_fake_wipe_tower.set_pos({ m_config.wipe_tower_x.get_at(m_plate_index), m_config.wipe_tower_y.get_at(m_plate_index) });
        // Validated on every process() run rather than only when the wipe tower step is (re)generated.
        // Moving the tower changes only wipe_tower_x/y, which invalidates psSkirtBrim but not psWipeTower,
        // so a validate call living inside _make_wipe_tower would be skipped and keep using the stale
        // position, missing a fresh collision. The tower geometry (tool_changes) is stored in the local
        // frame and is position independent, so re-checking here with the current position is correct.
        this->validate_compacted_wipe_tower_clearance();
    }

    if (this->set_started(psSkirtBrim)) {
        this->set_status(70, L("Generating skirt & brim"));

        if (time_cost_with_cache)
            start_time = (long long)Slic3r::Utils::get_current_time_utc();

        m_skirt.clear();
        m_skirt_brim_groups.clear();
        m_has_shared_per_object_skirt = false;
        m_skirt_convex_hull.clear();
        m_objectBrimAreasByInstance.clear();
        m_first_layer_convex_hull.points.clear();
        for (PrintObject *object : m_objects)  object->m_skirt.clear();

        //BBS: get the objects' indices when GCodes are generated
        ToolOrdering tool_ordering;
        unsigned int initial_extruder_id = (unsigned int)-1;
        bool         has_wipe_tower = false;
        std::vector<const PrintInstance*> 					print_object_instances_ordering;
        std::vector<const PrintInstance*>::const_iterator 	print_object_instance_sequential_active;
        std::vector<std::pair<coordf_t, std::vector<GCode::LayerToPrint>>> layers_to_print = GCode::collect_layers_to_print(*this);
        std::vector<unsigned int> printExtruders;
        // Per-object first-layer mixed-slot resolutions for the by-object remap below
        // (BBS reads them from m_sequential_print_data->object_tool_ordering_map).
        std::map<ObjectID, std::map<unsigned int, unsigned int>> seq_mixed_resolution;
        // Cleared on every process so a print-sequence or selector-mode change can never leave
        // stale object pointers behind; repopulated below only by the sequential selector path.
        m_sequential_dynamic_orderings.clear();
        if (this->config().print_sequence == PrintSequence::ByObject) {
            // Order object instances for sequential print.
            print_object_instances_ordering = sort_object_instances_by_model_order(*this);
            // A mixed slot is virtual; only its components reach a nozzle. These per-object orderings
            // are unsorted (no resolve_mixed_filaments), so expand the slots here for the grouping, the
            // unprintable sets and the slice-used lists. Because the expansion happens here rather than
            // on the sorted orderings, the first-layer used set lists every component of a mixed slot,
            // not just the one layer 0 resolves to. No-op without mixed filaments.
            const auto &is_mixed  = m_config.filament_is_mixed.values;
            const auto &comp_strs = m_config.filament_mixed_components.values;
            const bool  has_mixed = has_any_mixed_filament(is_mixed);
            std::vector<unsigned int> first_layer_used_filaments;
            std::vector<std::vector<unsigned int>> all_filaments;
            for (print_object_instance_sequential_active = print_object_instances_ordering.begin(); print_object_instance_sequential_active != print_object_instances_ordering.end(); ++print_object_instance_sequential_active) {
                tool_ordering = ToolOrdering(*(*print_object_instance_sequential_active)->print_object, initial_extruder_id);
                for (size_t idx = 0; idx < tool_ordering.layer_tools().size(); ++idx) {
                    auto layer_filament = tool_ordering.layer_tools()[idx].extruders;
                    if (has_mixed)
                        layer_filament = expand_mixed_filaments(layer_filament, is_mixed, comp_strs);
                    all_filaments.emplace_back(layer_filament);
                    if (idx == 0)
                        first_layer_used_filaments.insert(first_layer_used_filaments.end(), layer_filament.begin(), layer_filament.end());
                }
            }
            sort_remove_duplicates(first_layer_used_filaments);
            auto used_filaments = collect_sorted_used_filaments(all_filaments);
            this->set_slice_used_filaments(first_layer_used_filaments,used_filaments);

            auto physical_unprintables = this->get_physical_unprintable_filaments(used_filaments);
            auto geometric_unprintables = this->get_geometric_unprintable_filaments();
            if (has_mixed)
                expand_mixed_slots_in_unprintables(geometric_unprintables, is_mixed, comp_strs);
            auto filament_unprintable_volumes = this->get_filament_unprintable_flow(used_filaments);
            // Selector (per-layer regroup) prints skip the static grouping: their print-wide result
            // is stitched from the per-object plans after the ordering loop below.
            const bool dynamic_reorder = this->is_dynamic_group_reorder();
            if (!dynamic_reorder) {
                std::vector<int>filament_maps = this->get_filament_maps();
                auto map_mode = get_filament_map_mode();
                // Grouping returns a nozzle-aware result; the 1-based extruder map for the by-object
                // path is derived from it. It is computed in every static map mode (in manual modes it
                // mirrors the user's assignment) and published print-wide: GCode's per-nozzle
                // placeholder and config-index lookups read it via get_layered_nozzle_group_result(),
                // and without it sequential exports on multi-nozzle printers see an empty nozzle table
                // (e.g. nozzle_diameter_at_nozzle_id[]) and custom g-code fails to resolve.
                auto grouping_result = ToolOrdering::get_recommended_filament_maps(all_filaments, this, map_mode, physical_unprintables, geometric_unprintables, filament_unprintable_volumes);
                this->set_nozzle_group_result(std::make_shared<MultiNozzleUtils::LayeredNozzleGroupResult>(grouping_result));
                // Orca: the sequential write-back stays gated to auto modes. In manual modes the
                // config maps already carry the user's assignment (the per-object ToolOrdering below
                // consumes them directly), so a write-back would only re-store the pre-slice values;
                // keeping the gate avoids churning the config on every sequential manual slice.
                if (map_mode < FilamentMapMode::fmmManual) {
                    auto derived_maps = grouping_result.get_extruder_map(false);
                    if (!derived_maps.empty()) {
                        filament_maps = derived_maps;
                        // Write the maps back: used filaments adopt the engine's extruder/nozzle
                        // choice, unused ones keep their config assignment.
                        // Orca: the config maps are the merge base; fall back to a synthesized base
                        // when no producer sized them to the filament count (CLI runs until the
                        // per-filament synthesis lands there), where indexing per filament would
                        // run out of bounds.
                        std::vector<int> base_filament_map = m_config.filament_map.values;
                        if (base_filament_map.size() != derived_maps.size())
                            base_filament_map.assign(derived_maps.size(), 1);
                        std::vector<int> base_volume_map = m_config.filament_volume_map.values;
                        if (base_volume_map.size() != derived_maps.size())
                            base_volume_map.assign(derived_maps.size(), (int)nvtStandard);
                        update_filament_maps_to_config(FilamentGroupUtils::update_used_filament_values(base_filament_map, derived_maps, used_filaments),
                                                       FilamentGroupUtils::update_used_filament_values(base_volume_map, grouping_result.get_volume_map(), used_filaments),
                                                       grouping_result.get_nozzle_map());
                    }
                }
                // check map valid both in auto and mannual mode
                std::transform(filament_maps.begin(), filament_maps.end(), filament_maps.begin(), [](int value) {return value - 1; });
            }

            //        print_object_instances_ordering = sort_object_instances_by_max_z(print);
            const PrintObject                     *prev_planned_object = nullptr;
            unsigned int                           seq_last_extruder   = (unsigned int)-1;
            MultiNozzleUtils::NozzleStatusRecorder nozzle_status;
            std::vector<std::vector<int>>          nozzle_map_per_layer;
            std::vector<std::vector<unsigned int>> stitched_layer_filaments;
            print_object_instance_sequential_active = print_object_instances_ordering.begin();
            std::vector<unsigned int> used_mixed_filaments;
            for (; print_object_instance_sequential_active != print_object_instances_ordering.end(); ++print_object_instance_sequential_active) {
                const PrintObject *print_object = (*print_object_instance_sequential_active)->print_object;
                if (dynamic_reorder) {
                    if (print_object != prev_planned_object) {
                        // Plan each unique object once, threading the physical nozzle occupancy and
                        // the previous object's last filament into the next plan; repeated instances
                        // of an object reuse the plan, mirroring the export loop's reuse.
                        ToolOrdering ordering(*print_object, seq_last_extruder);
                        ordering.set_nozzle_status(nozzle_status);
                        ordering.sort_and_build_data(*print_object, seq_last_extruder);
                        nozzle_status = ordering.get_nozzle_status();
                        if (ordering.last_extruder() != static_cast<unsigned int>(-1))
                            seq_last_extruder = ordering.last_extruder();
                        const auto &object_maps = ordering.get_layered_nozzle_group_result().get_layer_filament_nozzle_maps();
                        nozzle_map_per_layer.insert(nozzle_map_per_layer.end(), object_maps.begin(), object_maps.end());
                        // Orca: the stitch input comes from the same orderings that produced the
                        // per-layer maps — the collection loop above is per-instance and seeded -1,
                        // so its layers are misaligned with these plans. layer_tools() of a sorted
                        // ordering already carries the planned per-layer filament order.
                        for (const auto &layer_tool : ordering.layer_tools())
                            stitched_layer_filaments.emplace_back(layer_tool.extruders);
                        m_sequential_dynamic_orderings[print_object] = std::move(ordering);
                        prev_planned_object = print_object;
                    }
                    tool_ordering = m_sequential_dynamic_orderings.at(print_object);
                } else {
                    tool_ordering = ToolOrdering(*print_object, initial_extruder_id);
                    tool_ordering.sort_and_build_data(*print_object, initial_extruder_id);
                    if (!tool_ordering.layer_tools().empty())
                        seq_mixed_resolution[print_object->id()] = tool_ordering.layer_tools().front().mixed_filament_resolution;
                }
                // Only sorted orderings have run resolve_mixed_filaments, so only they know which
                // mixed slots actually print.
                append(used_mixed_filaments, tool_ordering.used_mixed_filaments());
                if ((initial_extruder_id = tool_ordering.first_extruder()) != static_cast<unsigned int>(-1)) {
                    append(printExtruders, tool_ordering.tools_for_layer(layers_to_print.front().first).extruders);
                }
            }
            sort_remove_duplicates(used_mixed_filaments);
            this->set_slice_used_mixed_filaments(used_mixed_filaments);
            if (dynamic_reorder && m_objects.size() > 1) {
                // Stitch the per-object plans into one print-wide selector result. A single-object
                // sequential print publishes (and writes back) from its own ordering instead: the
                // per-object publish gate treats one object as not sequential.
                auto stitched = ToolOrdering::build_sequential_group_result(this, std::move(nozzle_map_per_layer), stitched_layer_filaments,
                                                                            stitched_layer_filaments, used_filaments, physical_unprintables,
                                                                            geometric_unprintables, filament_unprintable_volumes);
                this->set_nozzle_group_result(std::make_shared<MultiNozzleUtils::LayeredNozzleGroupResult>(stitched));
                update_to_config_by_nozzle_group_result(stitched);
            }
        }
        else {
            tool_ordering = this->tool_ordering();
            tool_ordering.assign_custom_gcodes(*this);

            std::vector<unsigned int> first_layer_used_filaments;
            if (!tool_ordering.layer_tools().empty())
                first_layer_used_filaments = tool_ordering.layer_tools().front().extruders;

            this->set_slice_used_filaments(first_layer_used_filaments, tool_ordering.all_extruders());
            this->set_slice_used_mixed_filaments(tool_ordering.used_mixed_filaments());
            has_wipe_tower = this->has_wipe_tower() && tool_ordering.has_wipe_tower();
            initial_extruder_id = tool_ordering.first_extruder();
            print_object_instances_ordering = chain_print_object_instances(*this);
            append(printExtruders, tool_ordering.tools_for_layer(layers_to_print.front().first).extruders);
        }

        auto objectExtruderMap = getObjectExtruderMap(*this);
        // Resolve mixed filament virtual slots to physical components so brim
        // extruder matching works correctly (mixed slot IDs are not present
        // in printExtruders after ToolOrdering::resolve_mixed_filaments).
        {
            const LayerTools *first_lt = nullptr;
            if (m_config.print_sequence != PrintSequence::ByObject && !tool_ordering.layer_tools().empty())
                first_lt = &tool_ordering.layer_tools().front();
            for (auto &[obj_id, ext_1based] : objectExtruderMap) {
                if (ext_1based == 0)
                    continue;
                const std::map<unsigned int, unsigned int> *resolution = nullptr;
                if (first_lt)
                    resolution = &first_lt->mixed_filament_resolution;
                else if (auto obj_it = seq_mixed_resolution.find(obj_id); obj_it != seq_mixed_resolution.end())
                    resolution = &obj_it->second;
                if (resolution) {
                    auto it = resolution->find(ext_1based - 1);
                    if (it != resolution->end())
                        ext_1based = it->second + 1;
                }
            }
        }
        std::vector<std::pair<ObjectID, unsigned int>> objPrintVec;
        for (const PrintInstance* instance : print_object_instances_ordering) {
            const ObjectID& print_object_ID = instance->print_object->id();
            bool existObject = false;
            for (auto& objIDPair : objPrintVec) {
                if (print_object_ID == objIDPair.first) existObject = true;
            }
            if (!existObject && objectExtruderMap.find(print_object_ID) != objectExtruderMap.end())
                objPrintVec.push_back(std::make_pair(print_object_ID, objectExtruderMap.at(print_object_ID)));
        }
        // Orca: Build both the old object-keyed brim map and the per-instance
        // maps used by skirt/brim groups.
        m_brimMap.clear();
        m_brimFilamentMap.clear();
        m_brimMapByInstance.clear();
        for (const auto& [object_id, filament] : objPrintVec)
            if (filament > 0)
                m_brimFilamentMap.emplace(object_id, filament - 1);
        m_first_layer_convex_hull.points.clear();
        if (this->has_brim()) {
            Polygons islands_area;
            make_brim(*this, this->make_try_cancel(), islands_area, m_brimMap,
                m_brimMapByInstance, objPrintVec, printExtruders,
                &m_objectBrimAreasByInstance);
            for (Polygon& poly_ex : islands_area)
                poly_ex.douglas_peucker(SCALED_RESOLUTION);
            for (Polygon &poly : union_(this->first_layer_islands(), islands_area))
                append(m_first_layer_convex_hull.points, std::move(poly.points));
        }


        // Belt brim: bound the first-layer convex hull by the lowest apron band, so
        // bed levelling and the initial purge line account for brim that reaches
        // ahead of every object.
        if (this->has_belt_brim()) {
            for (PrintObject *object : m_objects) {
                if (! object->has_belt_brim() || object->belt_brim_prologue().empty())
                    continue;
                const BeltBrimBand &lowest = object->belt_brim_prologue().front();
                for (const PrintInstance &instance : object->instances())
                    for (const ExPolygon &ex : lowest.areas) {
                        Polygon poly = ex.contour;
                        poly.translate(instance.shift);
                        append(m_first_layer_convex_hull.points, std::move(poly.points));
                    }
            }
        }

        // Unchanged for belt printers: _make_skirt() already returns early for them, and
        // the belt brim does not populate m_brimMapByInstance, which is what the
        // skirt/brim grouping reads.
        if (has_skirt() || has_infinite_skirt() || has_brim()) {
            // Generate skirt/brim groups after brim so per-object and draft-shield footprints
            // include brims when grouping and offsetting skirt loops.
            assert(m_skirt.empty());
            _make_skirt();
            if (m_config.print_sequence == PrintSequence::ByObject &&
                m_config.skirt_type == stPerObject &&
                this->has_shared_per_object_skirt()) {
                throw Slic3r::SlicingError(L("Per-object skirts cannot fit between the objects in By object print sequence.\n\nMove the objects farther apart, reduce brim/skirt size, switch Skirt type to Combined, or switch Print sequence to By layer."));
            }
        }

        this->finalize_first_layer_convex_hull();
        this->set_done(psSkirtBrim);
        if (m_pipeline_plugin_active) run_pipeline_hook(SlicingPipelineStepPlugin::psSkirtBrim, nullptr);

        if (time_cost_with_cache) {
            end_time = (long long)Slic3r::Utils::get_current_time_utc();
            *time_cost_with_cache = *time_cost_with_cache + end_time - start_time;
        }
    }
    //BBS
    for_each_object_step([&](PrintObject *obj) {
            return (!use_cache && need_slicing_objects.count(obj) != 0) || (use_cache && re_slicing_objects.count(obj) != 0);
        }, [&](PrintObject *obj) {
            const bool was_done = obj->is_step_done(posSimplifyPath);
            obj->simplify_extrusion_path();
            // Unlike every other seam (all inside the `if (!use_cache)` block above), this loop is
            // shared with the use_cache path (re_slicing_objects), so `!use_cache` must be checked
            // explicitly here to keep hooks from ever firing on cache-loaded (plugin-final) objects.
            if (!use_cache && m_pipeline_plugin_active && !was_done && obj->is_step_done(posSimplifyPath))
                run_pipeline_hook(SlicingPipelineStepPlugin::posSimplifyPath, obj);
        }, [](PrintObject *obj) {
            if (obj->set_started(posSimplifyPath))
                obj->set_done(posSimplifyPath);
            if (obj->set_started(posSimplifyInfill))
                obj->set_done(posSimplifyInfill);
            if (obj->set_started(posSimplifySupportPath))
                obj->set_done(posSimplifySupportPath);
        });

    // BBS
    bool has_adaptive_layer_height = false;
    for (PrintObject* obj : m_objects) {
        if (obj->model_object()->layer_height_profile.empty() == false) {
            has_adaptive_layer_height = true;
            break;
        }
    }
    if(!m_no_check /*&& !has_adaptive_layer_height*/)
    {
        using Clock                 = std::chrono::high_resolution_clock;
        auto            startTime   = Clock::now();
        std::optional<const FakeWipeTower *> wipe_tower_opt = {};
        // Orca: only a tower that is printed can collide with the objects.
        if (this->has_wipe_tower() && m_wipe_tower_data.tool_ordering.has_wipe_tower()) {
            m_fake_wipe_tower.set_pos({m_config.wipe_tower_x.get_at(m_plate_index), m_config.wipe_tower_y.get_at(m_plate_index)});
            wipe_tower_opt = std::make_optional<const FakeWipeTower *>(&m_fake_wipe_tower);
        }
        auto            conflictRes = ConflictChecker::find_inter_of_lines_in_diff_objs(m_objects, wipe_tower_opt);
        auto            endTime     = Clock::now();
        volatile double seconds     = std::chrono::duration_cast<std::chrono::milliseconds>(endTime - startTime).count() / (double) 1000;
        BOOST_LOG_TRIVIAL(info) << "gcode path conflicts check takes " << seconds << " secs.";

        m_conflict_result = conflictRes;
        if (conflictRes.has_value()) {
            BOOST_LOG_TRIVIAL(error) << boost::format("gcode path conflicts found between %1% and %2%")%conflictRes.value()._objName1 %conflictRes.value()._objName2;
        }
    }

    BOOST_LOG_TRIVIAL(info) << "Slicing process finished." << log_memory_info();

    {
        LifecycleEventContext ctx;
        ctx.id = std::to_string(m_model.id().id);
        ctx.name = get_model_name();
        ctx.code = LifecycleEvtCode::Ok;
        ctx.cancellation_check = [this]() { return canceled(); };
        fire_lifecycle_event(LifecycleEvent::SliceGeometryFinished, ctx);
    }
}

// G-code export process, running at a background thread.
// The export_gcode may die for various reasons (fails to process filename_format,
// write error into the G-code, cannot execute post-processing scripts).
// It is up to the caller to show an error message.
std::string Print::export_gcode(const std::string& path_template, GCodeProcessorResult* result, ThumbnailsGeneratorCallback thumbnail_cb)
{
    // output everything to a G-code file
    // The following call may die if the filename_format template substitution fails.
    std::string path = this->output_filepath(path_template);
    std::string message;
    if (!path.empty() && result == nullptr) {
        // Only show the path if preview_data is not set -> running from command line.
        message = L("Exporting G-code");
        message += " to ";
        message += path;
    } else
        message = L("Generating G-code");
    this->set_status(80, message);

    // The following line may die for multiple reasons.
    // Factory: use BeltGCode for belt printers, plain GCode otherwise.
    std::unique_ptr<GCode> gcode;
    if (m_config.belt_printer.value)
        gcode = std::make_unique<BeltGCode>();
    else
        gcode = std::make_unique<GCode>();
    //BBS: compute plate offset for gcode-generator
    const Vec3d origin = this->get_plate_origin();
    // IMEX firmware-managed zones: writer offset gets the IMEX shift so emitted gcode is
    // centered at bed origin; processor offset stays at plate_origin so the gcode-preview
    // visualizer renders the centered slice at the bed center rather than the prepare-view
    // zone placement. Both arms reduce to set_gcode_offset() semantics when shift is zero.
    // Derived here rather than read as pushed-in state, so an exporter reached without a
    // preceding process() (or after a config change that only invalidated psGCodeExport)
    // still emits in the frame the current config asks for.
    this->update_imex_slice_offset();
    const Vec2d imex_off = this->get_imex_slice_offset();
    gcode->set_gcode_offset_with_imex_shift(origin(0), origin(1), imex_off.x(), imex_off.y());
    gcode->do_export(this, path.c_str(), result, thumbnail_cb);
    gcode->export_layer_filaments(result);
    //BBS
    if (result != nullptr) {
        result->conflict_result = m_conflict_result;
        // Surface the slicer's per-filament nozzle grouping onto the post-slice result
        // the device GUI reads. This is the static L/R + rack subset the multi-nozzle path computes;
        // null for single-nozzle prints where nothing computes it. It is assigned after g-code
        // generation and read by no emitter, so it does not affect the emitted g-code.
        result->nozzle_group_result = this->get_layered_nozzle_group_result();
    }
    return path.c_str();
}

void Print::_make_skirt()
{
    // Belt printer: skirt is not compatible.
    if (m_config.belt_printer.value)
        return;
  
    const bool generate_skirt = this->has_skirt() || this->has_infinite_skirt();

    // First off we need to decide how tall the skirt must be.
    // The skirt_height option from config is expressed in layers, but our
    // object might have different layer heights, so we need to find the print_z
    // of the highest layer involved.
    // Note that unless has_infinite_skirt() == true
    // the actual skirt might not reach this $skirt_height_z value since the print
    // order of objects on each layer is not guaranteed and will not generally
    // include the thickest object first. It is just guaranteed that a skirt is
    // prepended to the first 'n' layers (with 'n' = skirt_height).
    // $skirt_height_z in this case is the highest possible skirt height for safety.
    coordf_t skirt_height_z = 0.;
    if (generate_skirt) {
        for (const PrintObject *object : m_objects) {
            size_t skirt_layers = this->has_infinite_skirt() ?
                object->layer_count() :
                std::min(size_t(m_config.skirt_height.value), object->layer_count());
            skirt_height_z = std::max(skirt_height_z, object->m_layers[skirt_layers-1]->print_z);
        }
    }

    struct ObjectSkirtHull {
        PrintObject* object;
        Polygon      hull;
    };

    // Orca: Build one local occupied hull per object from object/support
    // geometry up to skirt height. Instances translate this hull later.
    std::vector<ObjectSkirtHull> object_convex_hulls;
    for (PrintObject *object : m_objects) {
        Points object_points;
        // Get object layers up to skirt_height_z.
        for (const Layer *layer : object->m_layers) {
            if (generate_skirt && layer->print_z > skirt_height_z)
                break;
            for (const ExPolygon &expoly : layer->lslices)
                // Collect the outer contour points only, ignore holes for the calculation of the convex hull.
                append(object_points, expoly.contour.points);
        }
        // Get support layers up to skirt_height_z.
        for (const SupportLayer *layer : object->support_layers()) {
            if (generate_skirt && layer->print_z > skirt_height_z)
                break;
            layer->support_fills.collect_points(object_points);
        }

        object_convex_hulls.push_back({ object, Slic3r::Geometry::convex_hull(object_points) });
    }

    if (object_convex_hulls.empty())
        return;

    this->throw_if_canceled();

    // Skirt may be printed on several layers, having distinct layer heights,
    // but loops must be aligned so can't vary width/spacing
    // TODO: use each extruder's own flow
    double initial_layer_print_height = this->skirt_first_layer_height();
    Flow   flow = this->skirt_flow();
    float  spacing = flow.spacing();
    double mm3_per_mm = flow.mm3_per_mm();

    std::vector<size_t> extruders;
    std::vector<double> extruders_e_per_mm;
    {
        auto set_extruders = this->extruders();
        extruders.reserve(set_extruders.size());
        extruders_e_per_mm.reserve(set_extruders.size());
        for (auto &extruder_id : set_extruders) {
            extruders.push_back(extruder_id);
            extruders_e_per_mm.push_back(Extruder((unsigned int)extruder_id, &m_config, m_config.single_extruder_multi_material).e_per_mm(mm3_per_mm));
        }
    }

    // Initial skirt centerline offset from the occupied outline.
    // The skirt will touch the occupied outline if skirt_distance is zero.
    // Generate loops inward to outward; callers reverse them before G-code export.
    // Loop while we have less skirts than required or any extruder hasn't reached the min length if any.
    // !!! Correct object_skirt_loops function as necessery if append_skirt_loops_for_hull is changed
    auto append_skirt_loops_for_hull = [&](const Polygon& hull, ExtrusionEntityCollection& dst, bool collect_skirt_hull) {
        float distance = float(scale_(m_config.skirt_distance.value - spacing/2.));
        std::vector<coordf_t> extruded_length(extruders.size(), 0.);
        for (size_t i = m_config.skirt_loops, extruder_idx = 0; i > 0; -- i) {
            this->throw_if_canceled();
            // Offset the skirt outside.
            distance += float(scale_(spacing));
            // Generate the skirt centerline.
            Polygon loop;
            {
                // Orca: the hull already represents the occupied outline used for this skirt.
                Polygons loops = offset(hull, distance, jtRound, float(scale_(0.1)));
                Geometry::simplify_polygons(loops, scale_(0.05), &loops);
			    if (loops.empty())
				    break;
			    loop = loops.front();
            }
            // Extrude the skirt loop.
            ExtrusionLoop eloop(elrSkirt);
            eloop.paths.emplace_back(ExtrusionPath(
                ExtrusionPath(
                    erSkirt,
                    (float)mm3_per_mm,         // this will be overridden at G-code export time
                    flow.width(),
				    (float)initial_layer_print_height  // this will be overridden at G-code export time
                )));
            eloop.paths.back().polyline = Polyline3(loop.split_at_first_point());
            dst.append(eloop);
            if (m_config.min_skirt_length.value > 0) {
                // The skirt length is limited. Sum the total amount of filament length extruded, in mm.
                extruded_length[extruder_idx] += unscale<double>(loop.length()) * extruders_e_per_mm[extruder_idx];
                if (extruded_length[extruder_idx] < m_config.min_skirt_length.value) {
                    // Not extruded enough yet with the current extruder. Add another loop.
                    if (i == 1)
                        ++ i;
                } else {
                    assert(extruded_length[extruder_idx] >= m_config.min_skirt_length.value);
                    // Enough extruded with the current extruder. Extrude with the next one,
                    // until the prescribed number of skirt loops is extruded.
                    if (extruder_idx + 1 < extruders.size())
                        ++ extruder_idx;
                }
            } else {
                // The skirt length is not limited, extrude the skirt with the 1st extruder only.
            }
        }

        if (collect_skirt_hull)
            for (Polygon &poly : offset(hull, distance + 0.5f * float(scale_(spacing)), jtRound, float(scale_(0.1))))
                append(m_skirt_convex_hull, std::move(poly.points));
    };

    m_skirt.clear();
    m_skirt_brim_groups.clear();
    m_has_shared_per_object_skirt = false;
    for (const ObjectSkirtHull& object_hull : object_convex_hulls)
        object_hull.object->m_skirt.clear();

    if (m_config.skirt_type == stCombined || m_config.skirt_type == stPerObject) {
        struct SkirtBrimGroupItem {
            Points       occupied_points;
            ObjectID     object_id;
            size_t       instance_id;
            bool         emits_skirt;
        };

        // Orca: Each object instance can emit skirt/brim. Wipe tower is only an
        // obstacle here; it may merge nearby items, but does not emit anything.
        std::vector<SkirtBrimGroupItem> group_items;
        const coord_t grouping_offset = scale_(m_config.skirt_distance.value + m_config.skirt_loops.value * spacing);
        for (const ObjectSkirtHull& object_hull : object_convex_hulls) {
            PrintObject* object = object_hull.object;
            std::vector<size_t> object_item_indices;
            object_item_indices.reserve(object->instances().size());
            for (size_t instance_idx = 0; instance_idx < object->instances().size(); ++instance_idx) {
                const PrintInstance &instance = object->instances()[instance_idx];
                Points copy_points = object_hull.hull.points;
                for (Point &pt : copy_points)
                    pt += instance.shift;
                if (copy_points.size() < 3)
                    continue;

                object_item_indices.push_back(group_items.size());
                group_items.push_back({ std::move(copy_points), object->id(), instance_idx, true });
            }

            for (size_t item_idx : object_item_indices) {
                const ObjectInstanceID key{ object->id(), group_items[item_idx].instance_id };
                if (auto instance_brim_it = m_objectBrimAreasByInstance.find(key); instance_brim_it != m_objectBrimAreasByInstance.end())
                    for (const ExPolygon& area : instance_brim_it->second)
                        append(group_items[item_idx].occupied_points, area.contour.points);
            }
        }

        // Orca: the wipe tower contributes occupied area, but does not emit a skirt by itself.
        Points wipe_tower_points = this->first_layer_wipe_tower_corners();
        if (wipe_tower_points.size() >= 3)
            group_items.push_back({ std::move(wipe_tower_points), ObjectID(), size_t(-1), false });

        std::vector<size_t> parent(group_items.size());
        std::iota(parent.begin(), parent.end(), 0);
        // Orca: Use union-find so touching items can be merged while scanning.
        auto find_parent = [&parent](size_t idx) {
            while (parent[idx] != idx) {
                parent[idx] = parent[parent[idx]];
                idx = parent[idx];
            }
            return idx;
        };
        auto unite = [&parent, &find_parent](size_t a, size_t b) {
            a = find_parent(a);
            b = find_parent(b);
            if (a != b)
                parent[b] = a;
        };

        // Orca: Combined skirt starts with all items in the same group.
        if (m_config.skirt_type == stCombined && !group_items.empty())
            for (size_t i = 1; i < group_items.size(); ++i)
                unite(0, i);

        auto build_skirt_brim_groups = [&]() {
            struct SkirtBrimGroupData {
                Points                                           points;
                std::vector<ObjectInstanceID>                    instances;
                bool                                             emits_skirt = false;
            };

            std::map<size_t, SkirtBrimGroupData> grouped;
            for (size_t i = 0; i < group_items.size(); ++i) {
                SkirtBrimGroupData& group = grouped[find_parent(i)];
                append(group.points, group_items[i].occupied_points);
                if (group_items[i].object_id.valid())
                    group.instances.push_back({ group_items[i].object_id, group_items[i].instance_id });
                group.emits_skirt = group.emits_skirt || group_items[i].emits_skirt;
            }
            return grouped;
        };

        bool groups_changed = m_config.skirt_type == stPerObject;
        while (groups_changed) {
            groups_changed = false;
            auto grouped_points = build_skirt_brim_groups();
            std::vector<std::pair<size_t, Polygon>> group_envelopes;
            for (const auto& [root, group] : grouped_points) {
                if (group.points.size() < 3)
                    continue;

                // Orca: Only skirt-emitting groups are expanded by skirt distance;
                // obstacle-only groups stay at their occupied outline.
                Polygon envelope = Geometry::convex_hull(group.points);
                if (group.emits_skirt) {
                    // Orca: If the expanded skirt outline touches another group
                    // or obstacle, merge them and run the pass again.
                    Polygons envelopes = offset(envelope, grouping_offset, jtRound, float(scale_(0.1)));
                    if (envelopes.empty())
                        continue;
                    envelope = std::move(envelopes.front());
                }
                group_envelopes.emplace_back(root, std::move(envelope));
            }

            for (size_t i = 0; i < group_envelopes.size(); ++i) {
                for (size_t j = i + 1; j < group_envelopes.size(); ++j) {
                    const size_t root_i = find_parent(group_envelopes[i].first);
                    const size_t root_j = find_parent(group_envelopes[j].first);
                    if (root_i != root_j && !intersection(group_envelopes[i].second, group_envelopes[j].second).empty()) {
                        unite(root_i, root_j);
                        groups_changed = true;
                    }
                }
            }
        }

        std::vector<std::vector<BedExcludeRegion>> brim_exclusion_regions;
        if (has_bed_exclude_volumes(m_config)) {
            brim_exclusion_regions = translated_bed_exclusion_volumes_by_extruder(*this);
            for (std::vector<BedExcludeRegion> &regions : brim_exclusion_regions)
                regions.erase(std::remove_if(regions.begin(), regions.end(),
                    [](const BedExcludeRegion &region) { return !region.is_collision_volume(); }), regions.end());
        }
        const bool has_brim_exclusions = std::any_of(
            brim_exclusion_regions.begin(), brim_exclusion_regions.end(),
            [](const std::vector<BedExcludeRegion> &regions) { return !regions.empty(); });
        const bool has_nozzle_specific_brim_exclusions = has_brim_exclusions &&
            active_bed_exclude_volume_mode(m_config) != BedExcludeVolumeMode::Shared;

        auto make_brims_for_skirt_brim_group =
            [this, &brim_exclusion_regions, has_nozzle_specific_brim_exclusions]
            (const std::vector<ObjectInstanceID>& group_instances) {
            std::vector<SkirtBrimGroup::Brim> brims;
            std::vector<ObjectInstanceID> brim_instances;
            for (const ObjectInstanceID& instance : group_instances) {
                const auto brim_it = m_brimMapByInstance.find(instance);
                if (brim_it != m_brimMapByInstance.end() && !brim_it->second.empty())
                    brim_instances.push_back(instance);
            }

            auto brim_filament = [this](const ObjectInstanceID& instance) -> std::optional<unsigned int> {
                const auto it = m_brimFilamentMap.find(instance.object_id);
                return it == m_brimFilamentMap.end() ? std::nullopt :
                    std::optional<unsigned int>(it->second);
            };
            auto compatible_brim_nozzles =
                [this, &brim_filament, &brim_exclusion_regions, has_nozzle_specific_brim_exclusions]
                (const ObjectInstanceID& first, const ObjectInstanceID& second) {
                    // A brim with a chosen filament is only combined with brims chosen the same.
                    const int first_chosen  = get_object(first.object_id)->config().brim_filament_id.value;
                    const int second_chosen = get_object(second.object_id)->config().brim_filament_id.value;
                    if (first_chosen > 0 || second_chosen > 0)
                        return first_chosen == second_chosen;
                    if (!has_nozzle_specific_brim_exclusions)
                        return true;
                    const std::optional<unsigned int> first_filament = brim_filament(first);
                    const std::optional<unsigned int> second_filament = brim_filament(second);
                    return first_filament.has_value() && second_filament.has_value() &&
                        bed_exclusion_physical_extruders(
                            *this, { *first_filament, *second_filament },
                            brim_exclusion_regions.size(), 0).size() == 1;
                };

            const bool combine_group_brims = m_config.combine_brims && brim_instances.size() > 1;
            if (!combine_group_brims) {
                for (const ObjectInstanceID& instance : brim_instances) {
                    const std::optional<unsigned int> filament = brim_filament(instance);
                    if (filament.has_value())
                        brims.push_back({ m_brimMapByInstance.at(instance), { instance }, *filament });
                }
                return brims;
            }

            std::vector<size_t> brim_parent(brim_instances.size());
            std::iota(brim_parent.begin(), brim_parent.end(), 0);
            auto find_brim_parent = [&brim_parent](size_t idx) {
                while (brim_parent[idx] != idx) {
                    brim_parent[idx] = brim_parent[brim_parent[idx]];
                    idx = brim_parent[idx];
                }
                return idx;
            };
            auto unite_brims = [&brim_parent, &find_brim_parent](size_t a, size_t b) {
                a = find_brim_parent(a);
                b = find_brim_parent(b);
                if (a != b)
                    brim_parent[b] = a;
            };

            const coord_t brim_contact_distance = coord_t(brim_flow().scaled_spacing() * 2.);
            for (size_t i = 0; i < brim_instances.size(); ++i) {
                const auto area_i = m_objectBrimAreasByInstance.find(brim_instances[i]);
                if (area_i == m_objectBrimAreasByInstance.end())
                    continue;
                for (size_t j = i + 1; j < brim_instances.size(); ++j) {
                    const auto area_j = m_objectBrimAreasByInstance.find(brim_instances[j]);
                    if (area_j != m_objectBrimAreasByInstance.end() &&
                        compatible_brim_nozzles(brim_instances[i], brim_instances[j]) &&
                        !intersection_ex(offset_ex(area_i->second, brim_contact_distance, jtRound, SCALED_RESOLUTION), area_j->second).empty())
                        unite_brims(i, j);
                }
            }

            std::map<size_t, std::vector<ObjectInstanceID>> combined_brim_ids;
            for (size_t i = 0; i < brim_instances.size(); ++i)
                combined_brim_ids[find_brim_parent(i)].push_back(brim_instances[i]);

            for (const auto& [_, instances] : combined_brim_ids) {
                const std::optional<unsigned int> filament = brim_filament(instances.front());
                if (!filament.has_value())
                    continue;
                if (instances.size() == 1) {
                    const ObjectInstanceID& instance = instances.front();
                    brims.push_back({ m_brimMapByInstance.at(instance), { instance }, *filament });
                    continue;
                }

                ExPolygons combined_area;
                for (const ObjectInstanceID& instance : instances)
                    expolygons_append(combined_area, m_objectBrimAreasByInstance.at(instance));
                combined_area = union_ex(combined_area);
                const float scaled_resolution  = float(scaled(m_config.resolution.value));
                const float brim_cleanup_delta = std::max(scaled_resolution, float(SCALED_EPSILON));
                combined_area = offset2_ex(combined_area, brim_cleanup_delta, -brim_cleanup_delta, jtRound, scaled_resolution);

                // The group has one known physical nozzle. Clip after union and
                // cleanup so the geometry consumed by path generation remains
                // valid for the exact filament recorded on the combined brim.
                const std::vector<size_t> physical_extruders = bed_exclusion_physical_extruders(
                    *this, { *filament }, brim_exclusion_regions.size(), 0);
                const coord_t width_spacing_delta = std::max<coord_t>(
                    0, brim_flow().scaled_width() - brim_flow().scaled_spacing());
                const coord_t exclusion_clearance =
                    (width_spacing_delta + 1) / 2 + coord_t(SCALED_EPSILON);
                const ExPolygons exclusions = active_bed_exclusion_footprints(
                    brim_exclusion_regions, physical_extruders, 0.0,
                    std::max(0.0, skirt_first_layer_height()), Point(0, 0), exclusion_clearance);
                if (!exclusions.empty())
                    combined_area = diff_ex(combined_area, exclusions);
                if (combined_area.empty())
                    continue;

                Polygons islands_area;
                brims.push_back({ makeBrimInfillFromPlateCoordinates(combined_area, *this, islands_area),
                                  instances, *filament });
            }

            return brims;
        };

        auto grouped_points = build_skirt_brim_groups();
        for (auto& [_, group] : grouped_points) {
            if (!group.emits_skirt || group.points.size() < 3)
                continue;
            if (generate_skirt && m_config.skirt_type == stPerObject && group.instances.size() > 1)
                m_has_shared_per_object_skirt = true;
            // Orca: Group points already include the occupied outline, so don't
            // add skirt distance here again.
            ExtrusionEntityCollection group_skirt;
            if (generate_skirt)
                append_skirt_loops_for_hull(Geometry::convex_hull(group.points), group_skirt, true);
            std::vector<SkirtBrimGroup::Brim> group_brims = make_brims_for_skirt_brim_group(group.instances);
            if (!group_skirt.empty()) {
                group_skirt.reverse();
                // Orca: Keep m_skirt filled for code that still reads a flat
                // skirt collection.
                m_skirt.append(group_skirt.entities);
            }
            if (!group_skirt.empty() || !group_brims.empty())
                m_skirt_brim_groups.push_back({ std::move(group_skirt), std::move(group.instances), std::move(group_brims) });
        }
    }
}

void Print::finalize_first_layer_convex_hull()
{
    append(m_first_layer_convex_hull.points, m_skirt_convex_hull);
    if (m_first_layer_convex_hull.empty()) {
        // Neither skirt nor brim was extruded. Collect points of printed objects from 1st layer.
        for (Polygon &poly : this->first_layer_islands())
            append(m_first_layer_convex_hull.points, std::move(poly.points));
    }
    append(m_first_layer_convex_hull.points, this->first_layer_wipe_tower_corners());
    m_first_layer_convex_hull = Geometry::convex_hull(m_first_layer_convex_hull.points);
}

//BBS: add gcode file preload logic
void Print::export_gcode_from_previous_file(const std::string& file, GCodeProcessorResult* result, ThumbnailsGeneratorCallback thumbnail_cb)
{
    {
        LifecycleEventContext ctx;
        ctx.id = std::to_string(m_model.id().id);
        ctx.name = get_model_name();
        ctx.code = LifecycleEvtCode::Ok;
        ctx.msg  = file;
        ctx.cancellation_check = [this]() { return canceled(); };
        fire_lifecycle_event(LifecycleEvent::GCodeExportStarted, ctx);
    }

    try {
        GCodeProcessor processor;
        GCodeProcessor::s_IsBBLPrinter = is_BBL_printer();
        const Vec3d origin = this->get_plate_origin();
        processor.set_xy_offset(origin(0), origin(1));
        // Reloaded sliced projects re-estimate with the same nozzle-grouping slot context as the
        // original export; process_file re-derives the device-side nozzle grouping onto the result
        // (via ensure_nozzle_group_result), so the multi-nozzle send/monitor mapping survives here.
        if (result != nullptr && result->nozzle_group_result)
            processor.initialize_from_context(result->nozzle_group_result);
        processor.configure_exclusion_volume_path_check(this->config());
        //processor.enable_producers(true);
        processor.process_file(file);

        // filament seq is loaded from file, processor result will override the value
        auto filament_seq_loaded = result->filament_change_sequence;
        auto nozzle_seq_loaded   = result->nozzle_change_sequence;
        // Replaying the file does not run the original placeholder calculation.
        auto first_layer_bbox = result->first_layer_print_bbox;
        *result = std::move(processor.extract_result());
        result->filament_change_sequence = filament_seq_loaded;
        result->nozzle_change_sequence   = nozzle_seq_loaded;
        result->first_layer_print_bbox = first_layer_bbox;
    } catch (std::exception &ex) {
        BOOST_LOG_TRIVIAL(error) << __FUNCTION__ <<  boost::format(": found errors when process gcode file %1%") %file.c_str();
        {
            LifecycleEventContext ctx;
            ctx.id = std::to_string(m_model.id().id);
            ctx.name = get_model_name();
            ctx.code = LifecycleEvtCode::Error;
            ctx.msg  = file + "\n" + ex.what();
            ctx.cancellation_check = [this]() { return canceled(); };
            fire_lifecycle_event(LifecycleEvent::GCodeExportFinished, ctx);
        }
        throw Slic3r::RuntimeError(
            // TRN %1% is a file path.
            Slic3r::format(L("Failed to process the G-code file %1% from the previous 3MF file."), file) + "\n");
    }

    BOOST_LOG_TRIVIAL(info) << __FUNCTION__ <<  boost::format(":  process the G-code file %1% successfully")%file.c_str();

    {
        LifecycleEventContext ctx;
        ctx.id = std::to_string(m_model.id().id);
        ctx.name = get_model_name();
        ctx.code = LifecycleEvtCode::Ok;
        ctx.msg  = file;
        ctx.cancellation_check = [this]() { return canceled(); };
        fire_lifecycle_event(LifecycleEvent::GCodeExportFinished, ctx);
    }
}

void Print::reload_gcode_moves(GCodeProcessorResult* result) const
{
    GCodeProcessor processor;
    GCodeProcessor::s_IsBBLPrinter = is_BBL_printer();
    const Vec3d origin = this->get_plate_origin();
    processor.set_xy_offset(origin(0), origin(1));
    // Estimate the per-move times with the same nozzle-grouping slot context as the export.
    if (result->nozzle_group_result)
        processor.initialize_from_context(result->nozzle_group_result);
    try {
        processor.process_file(result->filename);
    } catch (const std::exception& ex) {
        // The edited file is what gets printed, so failing to preview it must not fail the slice.
        BOOST_LOG_TRIVIAL(error) << __FUNCTION__ << ": cannot re-read the G-code file " << result->filename << ": " << ex.what();
        std::lock_guard<std::mutex> lock(result->result_mutex);
        result->lines_ends.clear();
        return;
    }

    GCodeProcessorResult& reloaded = processor.result();
    std::lock_guard<std::mutex> lock(result->result_mutex);
    result->moves      = std::move(reloaded.moves);
    result->lines_ends = std::move(reloaded.lines_ends);
}

} // namespace Slic3r

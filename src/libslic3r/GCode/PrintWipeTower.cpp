#ifdef _WIN32
// Keep this first. A header below reaches boost/regex, whose w32_regex_traits
// needs the Win32 types declared already.
#include <Windows.h>
#endif

#include "../PrintBase.hpp"
#include <utility>
#include <string>
#include <mutex>
#include <vector>
#include "../libslic3r.h"
#include "../calib.hpp"
#include <cassert>
#include "../CustomGCode.hpp"
#include "../ObjectID.hpp"
#include <cstddef>
#include "../Point.hpp"
#include "../Polygon.hpp"
#include "../Geometry.hpp"
#include <map>
#include <cmath>
#include <Eigen/Geometry>
#include <set>
#include "../Slicing.hpp"
#include <cstdlib>
#include "../TriangleSelector.hpp"
#include "AdaptivePAProcessor.hpp"
#include <exception>
#include <ostream>
#include "../ExPolygon.hpp"
#include "../Layer.hpp"
#include "../FilamentGroup.hpp"
#include <memory>
#include "../FilamentGroupUtils.hpp"
#include "../MultiNozzleUtils.hpp"
#include <chrono>
#include <optional>
#include "GCodeProcessor.hpp"
#include "../ThumbnailData.hpp"
#include "../ExtrusionEntity.hpp"
#include <math.h>
#include "../CommonDefs.hpp"
#include <ios>
#include <iomanip>
#include <tuple>
#include "../Surface.hpp"
#include "../Circle.hpp"
#include "../Polyline.hpp"
#include "../ArcFitter.hpp"
#include <cstdio>
#include <boost/filesystem/operations.hpp>
#include <boost/thread/lock_types.hpp>
#include <iterator>
#include "../TriangleMesh.hpp"
#include "../Config.hpp"
#include "../Exception.hpp"
#include "../IMEXHelpers.hpp"
#include "../IMEXZones.hpp"
#include "../Print.hpp"
#include "../BoundingBox.hpp"
#include "../ClipperUtils.hpp"
#include "../ExclusionVolumeGeometry.hpp"
#include "../Extruder.hpp"
#include "../FilamentMixer.hpp"
#include "../Flow.hpp"
#include "../Geometry/ConvexHull.hpp"
#include "../I18N.hpp"
#include "../LifecycleEvents.hpp"
#include "../ParallelForFirstError.hpp"
#include "../ShortestPath.hpp"
#include "../Thread.hpp"
#include "../Time.hpp"
#include "../BeltTransform.hpp"
#include "WipeTower.hpp"
#include "WipeTower2.hpp"
#include "WipeTowerEstimate.hpp"
#include "../Utils.hpp"
#include "../PrintConfig.hpp"
#include "../MaterialType.hpp"
#include "../Model.hpp"
#include "../format.hpp"
#include "../LocalesUtils.hpp"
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

#include "ConflictChecker.hpp"

#include <codecvt>
#include "../PlaceholderParser.hpp"
#include "../SurfaceCollection.hpp"
#include "../BeltBrim.hpp"

namespace fs = boost::filesystem;

using namespace nlohmann;

// Mark string for localization and translate.
#define L(s) Slic3r::I18N::translate(s)

namespace Slic3r {

// ---------------------------------------------------------------------------------------------
// Clearance rule for a prime tower compacted by wipe_tower_no_sparse_layers.
// Ported from BambuStudio and adapted to Orca's printer config: Orca has no
// prime_tower_lift_height (z_hop alone bounds the spiral), spells the toolhead radius
// extruder_clearance_radius, and derives the spiral slope from the per-filament travel_slope instead
// of one global constant.
// ---------------------------------------------------------------------------------------------

double compacted_tower_footprint_padding(const PrintConfig &config, double brim_width)
{
    // The brim is deposited material like any other and reaches past the wall on the first layer, so
    // the sweeping rod has to clear it too.
    //
    // On top of it, two effects make a nominal outline fall short of the printed tower on its low
    // corner even though it overshoots by millimetres on the high one: WipeTower re-centres the tower
    // by rib_offset once its first-layer wall is known, and the precise check hulls extrusion centre
    // lines, so the deposited material reaches half a line width further still. Allowing a line width
    // per side covers both, which is what keeps an estimated footprint enclosing the real one and the
    // pre-slice check stricter than the precise one.
    return std::max(0., brim_width) + 2. * config.nozzle_diameter.get_at(0);
}

Polygons compacted_wipe_tower_rings(const CompactedTowerZone &zone, bool any_body_tier)
{
    Polygons rings = zone.grown_nozzle;
    if (any_body_tier)
        append(rings, zone.grown_body);
    return rings;
}

CompactedTowerZone compacted_wipe_tower_zone(const PrintConfig &config, const Polygon &tower_footprint)
{
    CompactedTowerZone zone;
    if (tower_footprint.points.empty())
        return zone;

    // Spiral Z-hop at wipe-tower entry (the G3 Z I J that GCodeWriter emits for a SpiralLift) starts on
    // the tower outline at a low Z. The spiral centre sits one radius away from the start point, so the
    // circle reaches 2 * radius beyond the outline. radius = lift / (2*pi*atan(travel_slope)) is the
    // same formula GCodeWriter uses; both are per filament, so take the widest any filament can make.
    double spiral_reach = 0.;
    for (size_t i = 0; i < config.z_hop.size(); ++i) {
        const double lift = std::min(double(config.z_hop.get_at(i)), 5.);
        if (lift < EPSILON)
            continue;
        const double slope = i < config.travel_slope.size() ? double(config.travel_slope.get_at(i)) : 0.;
        if (slope < EPSILON)
            continue;
        spiral_reach = std::max(spiral_reach, 2. * lift / (2. * PI * std::atan(slope)));
    }

    // Working footprint = outline grown by the spiral envelope. All later clearance tests use this, so
    // a travel that leaves the deposited wall at low Z is still treated as part of the tower.
    zone.hull = tower_footprint;
    if (spiral_reach > EPSILON) {
        const Polygons grown = offset(tower_footprint, float(scale_(spiral_reach)), jtRound, scale_(0.1));
        if (! grown.empty())
            zone.hull = Geometry::convex_hull(grown);
    }

    // The rod sweeps the whole X axis, so its keep-out band is the tower's Y span widened by half
    // the nozzle-to-rod offset per side (the instance carries the other half). Orca's sequential
    // check has no such margin, having had no option to read it from until now.
    zone.bbox_rod = zone.hull.bounding_box();
    zone.bbox_rod.offset(scale_(config.extruder_clearance_dist_to_rod.value * 0.5));

    // Horizontal clearance, mirroring the sequential print check down to how the distance is split:
    // there each of the two object hulls grows by half of extruder_clearance_radius, so the two
    // outlines touch exactly when the objects are the full radius apart. Splitting it the same way
    // here (half on the tower, half on the instance in compacted_wipe_tower_clearance) states the
    // same criterion, and it is what lets the plater draw both outlines: they meet at the instant the
    // check trips, instead of one of them being already buried inside the other. The smaller
    // MAX_OUTER_NOZZLE_DIAMETER tier is the bare nozzle cone, the only part narrow enough to sit
    // beside an object rising less than nozzle_height. The 0.2 mm shaved off is the same rounding
    // slack the sequential check applies, 0.1 mm per side. Both rings are built here; which one a
    // given object is measured against depends on its own height and is decided in
    // compacted_wipe_tower_clearance().
    zone.body_radius  = config.extruder_clearance_radius.value;
    zone.grown_body   = offset(zone.hull, float(scale_(compacted_tower_half_clearance(zone.body_radius))), jtRound, scale_(0.1));
    zone.grown_nozzle = offset(zone.hull, float(scale_(compacted_tower_half_clearance(MAX_OUTER_NOZZLE_DIAMETER))), jtRound, scale_(0.1));
    return zone;
}

CompactedTowerClearance compacted_wipe_tower_clearance(const PrintConfig &config, const CompactedTowerZone &zone,
                                                      const Polygon &inst_hull, double object_rise)
{
    BoundingBox inst_bbox = inst_hull.bounding_box();
    inst_bbox.offset(scale_(config.extruder_clearance_dist_to_rod.value * 0.5));

    // Only the Y span matters for the rod: it spans the whole X axis, so an object sharing the tower's
    // Y band passes under it however far apart the two are in X.
    const bool overlaps_in_y = std::min(inst_bbox.max.y(), zone.bbox_rod.max.y()) - std::max(inst_bbox.min.y(), zone.bbox_rod.min.y()) > 0;

    CompactedTowerClearance result;
    result.far_clearance = overlaps_in_y ? config.extruder_clearance_height_to_rod.value : config.extruder_clearance_height_to_lid.value;

    // The rod and the lid are the only obstacles once the object stands far enough away. Closer than
    // the toolhead radius it is the head body itself that hits the object, and it does so as soon as
    // the object rises past the nozzle cone, which is far below the rod.
    // The instance carries the other half of each clearance, the tower rings already hold the first
    // half; see compacted_wipe_tower_zone(). Both halves are needed for the verdict to mean
    // "a full radius apart", and drawing what is tested is what keeps the plater honest.
    //
    // Which tier applies is a property of this object alone: the head body sits above the nozzle cone,
    // so it cannot reach an object that stays below nozzle_height however close it stands, and however
    // tall the rest of the plate is.
    const bool object_is_short = object_rise <= double(config.nozzle_height.value) + EPSILON;
    result.body_clearance      = object_is_short ? double(MAX_OUTER_NOZZLE_DIAMETER) : zone.body_radius;

    const Polygons inst_near_nozzle = offset(inst_hull, float(scale_(compacted_tower_half_clearance(MAX_OUTER_NOZZLE_DIAMETER))), jtRound, scale_(0.1));
    const bool     near_nozzle      = ! intersection(zone.grown_nozzle, inst_near_nozzle).empty();
    result.near_body                = false;
    result.near_nozzle              = near_nozzle;
    if (! object_is_short) {
        const Polygons inst_near_body = offset(inst_hull, float(scale_(compacted_tower_half_clearance(zone.body_radius))), jtRound, scale_(0.1));
        result.near_body              = ! intersection(zone.grown_body, inst_near_body).empty();
    }

    result.allowed_rise = result.far_clearance;
    if (near_nozzle)
        result.allowed_rise = 0.;
    else if (result.near_body)
        result.allowed_rise = std::min(result.far_clearance, double(config.nozzle_height.value));
    return result;
}

Polygon compacted_wipe_tower_offender_outline(const Polygon &inst_hull, double body_clearance)
{
    // Exactly the half-clearance the check grew this instance by, so the halo drawn around an object is
    // the very outline that was tested against the tower ring of the same tier. Passing the clearance
    // the object was actually judged on keeps a short object from being drawn with the wide ring it is
    // not subject to.
    const Polygons grown = offset(inst_hull, float(scale_(compacted_tower_half_clearance(body_clearance))), jtRound, scale_(0.1));
    return grown.empty() ? inst_hull : grown.front();
}

// Shared user-facing message for every compacted-tower clearance failure. Height-limit and too-close
// are the same class of layout violation under "No sparse layers", so they share one wording.
static std::string compacted_wipe_tower_clearance_error()
{
    return L("The relative position of the model and the prime tower does not meet the requirements of the \"No sparse layers\" feature. Please adjust their relative positions, lower the model height, or turn off \"No sparse layers\".");
}

// Convex hull of one print instance in bed coordinates, the same outline both compacted tower checks
// compare against the tower.
static Polygon compacted_tower_print_instance_hull(const PrintObject &object, const PrintInstance &instance)
{
    Points pts;
    for (const ModelVolume *v : object.model_object()->volumes) {
        if (! v->is_model_part())
            continue;
        Polygon hull = v->get_convex_hull_2d(Geometry::assemble_transform(Vec3d::Zero(), instance.model_instance->get_rotation(),
                                                                          instance.model_instance->get_scaling_factor(), instance.model_instance->get_mirror()));
        hull.translate(instance.shift - object.center_offset());
        append(pts, hull.points);
    }
    return pts.empty() ? Polygon() : Geometry::convex_hull(pts);
}

// Footprint the compacted prime tower is expected to occupy on the plate, in bed coordinates.
// Before psWipeTower has run there is no tower geometry at all, so this falls back to the same
// estimate the plater builds its preview box from. Answering while the user is still arranging the
// plate is the whole point of the pre-slice check, and an estimate is all that can be had then.
static Polygon estimated_wipe_tower_footprint(const Print &print)
{
    const PrintConfig &config        = print.config();
    const size_t       filaments_cnt = print.extruders().size();
    if (filaments_cnt == 0)
        return Polygon();

    const WipeTowerData &wtd = print.wipe_tower_data(filaments_cnt);

    double width, depth, brim;
    Vec2d  local_min;
    if (wtd.bbx.size().x() > EPSILON && wtd.bbx.size().y() > EPSILON) {
        // The tower has already been generated once, so use its real box (brim included) instead of
        // re-estimating. Same frame first_layer_wipe_tower_corners() works in.
        width     = wtd.bbx.size().x();
        depth     = wtd.bbx.size().y();
        local_min = wtd.bbx.min + wtd.rib_offset.cast<double>();
        brim      = 0.;
    } else {
        depth = wtd.depth;
        if (depth < EPSILON)
            return Polygon();
        // PartPlate::estimate_wipe_tower_size() squares the rib tower off and the preview box the user
        // drags around is built from that, so match it here rather than keeping the nominal width.
        width     = config.wipe_tower_wall_type.value == WipeTowerWallType::wtwRib ? depth : double(config.prime_tower_width.value);
        local_min = Vec2d::Zero();
        brim      = double(wtd.brim_width);
    }

    const double padding = compacted_tower_footprint_padding(config, brim);
    local_min -= Vec2d(padding, padding);
    width += 2. * padding;
    depth += 2. * padding;

    const Eigen::Rotation2Dd rot(Geometry::deg2rad(config.wipe_tower_rotation_angle.value));
    const Vec2d              translate(config.wipe_tower_x.get_at(print.get_plate_index()) + print.get_plate_origin()(0),
                                       config.wipe_tower_y.get_at(print.get_plate_index()) + print.get_plate_origin()(1));

    Polygon footprint;
    for (const Vec2d &corner : { local_min,
                                 Vec2d(local_min.x() + width, local_min.y()),
                                 Vec2d(local_min.x() + width, local_min.y() + depth),
                                 Vec2d(local_min.x(),         local_min.y() + depth) }) {
        const Vec2d p = rot * corner + translate;
        footprint.points.emplace_back(scale_(p.x()), scale_(p.y()));
    }
    return footprint;
}

// Pre-slice counterpart of validate_compacted_wipe_tower_clearance(). It applies the same clearance
// rule to the objects near the toolhead, but to an estimated tower footprint instead of the real
// tool-change extrusions, which is what lets it run from Print::validate() before anything has been
// sliced. Reporting through polygons / height_polygons rather than by throwing is what puts the
// collision area and the height limit plane on the plater, exactly the way sequential printing does it.
StringObjectException Print::compacted_wipe_tower_clearance_valid(const Print &print, Polygons *polygons, std::vector<std::pair<Polygon, float>> *height_polygons)
{
    const PrintConfig &config = print.config();
    // Orca: when only the support could change filaments, whether there is a tower at all is left to
    // validate_compacted_wipe_tower_clearance(), once slicing has told.
    if (! wipe_tower_sparse_layers_skipped(config) || config.print_sequence != PrintSequence::ByLayer || ! print.wipe_tower_certain_before_slicing())
        return {};

    const CompactedTowerZone zone = compacted_wipe_tower_zone(config, estimated_wipe_tower_footprint(print));
    if (zone.empty())
        return {};

    StringObjectException exception;
    Polygons              offenders;
    bool                  body_tier_used = false;
    for (const PrintObject *object : print.objects()) {
        const double object_top = unscaled<double>(object->print_z_max());
        for (const PrintInstance &instance : object->instances()) {
            const Polygon inst_hull = compacted_tower_print_instance_hull(*object, instance);
            if (inst_hull.points.empty())
                continue;
            const CompactedTowerClearance clearance = compacted_wipe_tower_clearance(config, zone, inst_hull, object_top);
            // Orca: away from the toolhead only the rod and the lid limit an object, and whether it reaches
            // them depends on how far the compacted tower has grown by each tool change, which only slicing
            // tells. Measured from the plate, any object taller than the lid clearance was refused wherever
            // it stood. validate_compacted_wipe_tower_clearance() judges those against the real tower.
            if (! clearance.near_nozzle && ! clearance.near_body)
                continue;
            // Orca: closer, the rise is measured from the plate, the tower base being unknown before slicing,
            // which errs strict. Next to the nozzle an object may not rise at all, and within the toolhead
            // radius it is taller than nozzle_height, the most it may rise there, so either way it is refused.
            body_tier_used = body_tier_used || compacted_tower_body_tier(clearance);

            // Height-limit and too-close cases share one user-facing message: both mean the layout
            // violates the "No sparse layers" clearance rule, and the remedies are the same.
            const std::string msg = compacted_wipe_tower_clearance_error();
            if (exception.string.empty()) {
                exception.string = msg;
                exception.object = instance.model_instance;
            } else {
                // Same wording for every offender; keep a single copy and drop the object pointer.
                exception.object = nullptr;
            }
            const Polygon outline = compacted_wipe_tower_offender_outline(inst_hull, clearance.body_clearance);
            offenders.emplace_back(outline);
            if (height_polygons)
                height_polygons->emplace_back(outline, float(clearance.allowed_rise));
        }
    }

    // Draw the tower's keep-out ring alongside the offending objects, so the collision area reads as
    // "this object reaches into the space the toolhead needs around the tower" rather than as a lone
    // highlighted object. Emitted only on a real collision; the plater discards polygons otherwise.
    // Only the rings some object on this plate is actually measured against are drawn, so that a ring
    // and an object outline touching always means that object is over its limit.
    if (polygons && ! offenders.empty()) {
        append(*polygons, compacted_wipe_tower_rings(zone, body_tier_used));
        append(*polygons, offenders);
    }
    return exception;
}

// With wipe_tower_no_sparse_layers the tower only grows on layers that carry a real toolchange,
// so it ends up far below the object and the nozzle has to descend to it. While the nozzle sits
// down on the compacted tower the rod is at tower_z + extruder_clearance_height_to_rod, and it
// sweeps the tower's Y band across the whole X axis. Anything already printed above that line and
// sharing the band gets hit. Nearer than the toolhead radius the head body hits the object well before
// the rod does, which is the horizontal half of the same problem. The spiral Z-hop that opens a wipe-
// tower travel also leaves the extrusion outline at a low Z, so the footprint used here is the
// deposited hull grown by the spiral circle's maximum reach. This mirrors both clearance checks of
// sequential printing, except that the tower is revisited over and over, so every object is compared
// against it.
void Print::validate_compacted_wipe_tower_clearance() const
{
    // Nothing to check when the tower is not compacted: it then follows the object as usual and the
    // regular by-layer clearance check already covers it. Asking wipe_tower_sparse_layers_skipped()
    // rather than the raw option keeps this from rejecting plates whose tower is in fact full height.
    if (! wipe_tower_sparse_layers_skipped(m_config) || m_config.print_sequence != PrintSequence::ByLayer)
        return;

    const std::vector<std::vector<WipeTower::ToolChangeResult>> &tool_changes = m_wipe_tower_data.tool_changes;
    if (tool_changes.empty() || m_objects.empty())
        return;

    // Same accumulation the G-code emitter runs, so validation and output cannot disagree.
    const std::vector<float> tower_z = compute_compacted_wipe_tower_z(tool_changes, float(m_config.z_offset.value));

    // Wipe tower footprint: build it from the ACTUAL tool-change extrusions rather than the nominal
    // width x depth rectangle returned by first_layer_wipe_tower_corners(). With a rib wall the printed
    // wall bulges past the nominal box and the first-layer brim reaches even further; the nominal box
    // (m_wipe_tower_data.bbx) undercounts that outermost extent by several millimetres, which is
    // exactly the extent that decides how close the sweeping rod comes to a neighbouring object. The
    // extrusion end-points are stored in the wipe-tower local frame, so we map them to the bed frame
    // with the same transform the G-code emitter applies. The two emitters differ in where rib_offset
    // enters: WipeTowerIntegration::append_tcr() (type 1) rotates the point and then adds the offset,
    // append_tcr2() (type 2) adds it before rotating. On a rotated rib-wall tower the two land several
    // millimetres apart, which is exactly the margin this check measures, so follow the emitter in use.
    const Eigen::Rotation2Dd wt_rot(Geometry::deg2rad(m_config.wipe_tower_rotation_angle.value));
    const Vec2d              wt_translate(m_config.wipe_tower_x.get_at(m_plate_index) + m_origin(0),
                                          m_config.wipe_tower_y.get_at(m_plate_index) + m_origin(1));
    const Vec2d              rib_off        = m_wipe_tower_data.rib_offset.cast<double>();
    const bool               rib_off_rotates = this->wipe_tower_type() == WipeTowerType::Type2;
    auto to_bed = [&wt_rot, &wt_translate, &rib_off, rib_off_rotates](const Vec2d &pt) {
        return rib_off_rotates ? Vec2d(wt_rot * (pt + rib_off) + wt_translate) : Vec2d(wt_rot * pt + wt_translate + rib_off);
    };

    Points tower_pts;
    for (const std::vector<WipeTower::ToolChangeResult> &layer : tool_changes) {
        if (layer.empty() || wipe_tower_layer_is_sparse(layer))
            continue;
        for (const WipeTower::ToolChangeResult &tcr : layer)
            for (size_t i = 0; i < tcr.extrusions.size(); ++i) {
                // A zero width marks a travel end-point. Keep it only when it opens a real extrusion, so
                // the hull covers the deposited material and nothing else; travels reach a bit further out
                // than the walls do.
                const WipeTower::Extrusion &e = tcr.extrusions[i];
                if (e.width == 0.f && (i + 1 == tcr.extrusions.size() || tcr.extrusions[i + 1].width == 0.f))
                    continue;
                const Vec2d p = to_bed(Vec2d(e.pos.x(), e.pos.y()));
                tower_pts.emplace_back(scale_(p.x()), scale_(p.y()));
            }
    }
    if (tower_pts.empty())
        return;

    const CompactedTowerZone zone = compacted_wipe_tower_zone(m_config, Geometry::convex_hull(tower_pts));
    if (zone.empty())
        return;

    for (const PrintObject *object : m_objects) {
        const double object_top = unscaled<double>(object->print_z_max());
        for (const PrintInstance &instance : object->instances()) {
            const Polygon inst_hull = compacted_tower_print_instance_hull(*object, instance);
            if (inst_hull.points.empty())
                continue;

            // Report the worst layer rather than the first offending one, it is the one that explains the
            // collision best. The rise has to be known before the clearance: it is what selects the
            // horizontal tier, the nozzle cone being out of the head body's reach.
            double max_rise = 0.;
            for (size_t i = 0; i < tool_changes.size(); ++i) {
                if (tool_changes[i].empty() || wipe_tower_layer_is_sparse(tool_changes[i]))
                    continue;
                // Nothing above the current layer exists yet, so a tall object only counts up to it.
                const double rise = std::min(object_top, double(tool_changes[i].front().print_z)) - tower_z[i];
                if (rise > max_rise)
                    max_rise = rise;
            }

            const CompactedTowerClearance clearance = compacted_wipe_tower_clearance(m_config, zone, inst_hull, max_rise);
            if (max_rise <= clearance.allowed_rise + EPSILON)
                continue;
            // Same wording as compacted_wipe_tower_clearance_valid(): height-limit and too-close
            // share one message, since both are layout violations of "No sparse layers".
            throw Slic3r::SlicingError(compacted_wipe_tower_clearance_error());
        }
    }
}

Points Print::first_layer_wipe_tower_corners(bool check_wipe_tower_existance) const
{
    Points corners;
    if (check_wipe_tower_existance && (!has_wipe_tower() || m_wipe_tower_data.tool_changes.empty()))
        return corners;
    {
        double width = m_wipe_tower_data.bbx.max.x() - m_wipe_tower_data.bbx.min.x();
        double depth = m_wipe_tower_data.bbx.max.y() -m_wipe_tower_data.bbx.min.y();
        Vec2d  pt0   = m_wipe_tower_data.bbx.min + m_wipe_tower_data.rib_offset.cast<double>();
        
        // First the corners.
        std::vector<Vec2d> pts = { pt0,
                                   Vec2d(pt0.x()+width, pt0.y()),
                                   Vec2d(pt0.x()+width, pt0.y()+depth),
                                   Vec2d(pt0.x(),pt0.y()+depth)
                                 };

        // Now the stabilization cone, which only a Type2 tower with a cone wall prints.
        Vec2d center = (pts[0] + pts[2])/2.;
        const bool   has_cone   = wipe_tower_type() == WipeTowerType::Type2 && m_config.wipe_tower_wall_type.value == WipeTowerWallType::wtwCone;
        const double cone_angle = has_cone ? m_config.wipe_tower_cone_angle.value : 0.;
        const auto [cone_R, cone_x_scale] = WipeTower2::get_wipe_tower_cone_base(m_config.prime_tower_width, m_wipe_tower_data.height, m_wipe_tower_data.depth, cone_angle);
        double r = cone_R + m_wipe_tower_data.brim_width;
        for (double alpha = 0.; alpha<2*M_PI; alpha += M_PI/20.)
            pts.emplace_back(center + r*Vec2d(std::cos(alpha)/cone_x_scale, std::sin(alpha)));

        for (Vec2d& pt : pts) {
            pt = Eigen::Rotation2Dd(Geometry::deg2rad(m_config.wipe_tower_rotation_angle.value)) * pt;
            //Orca: offset the wipe tower to the plate origin
            pt += Vec2d(m_config.wipe_tower_x.get_at(m_plate_index) + m_origin(0), m_config.wipe_tower_y.get_at(m_plate_index) + m_origin(1));
            corners.emplace_back(Point(scale_(pt.x()), scale_(pt.y())));
        }
    }
    return corners;
}

const WipeTowerData &Print::wipe_tower_data(size_t filaments_cnt) const
{
    // Until the tower is generated, size it with the estimate the GUI/CLI placement uses, so
    // validation cannot reject a position the clamp just accepted.
    if (is_step_done(psWipeTower) || filaments_cnt == 0)
        return m_wipe_tower_data;

    double max_height   = 0.;
    double layer_height = std::numeric_limits<double>::max();
    for (const PrintObject *object : m_objects) {
        max_height   = std::max(max_height, unscale_(double(object->size().z())));
        layer_height = std::min(layer_height, object->config().layer_height.value);
    }
    if (max_height < EPSILON)
        return m_wipe_tower_data;

    const WipeTowerFootprint footprint = estimate_wipe_tower_footprint(m_config, this->wipe_tower_type(), this->extruders(true), layer_height, max_height);
    WipeTowerData &data = const_cast<Print *>(this)->m_wipe_tower_data;
    data.depth      = float(footprint.depth);
    data.width      = float(footprint.width);
    data.brim_width = float(footprint.brim_width);
    return m_wipe_tower_data;
}

void Print::_make_wipe_tower()
{
    // Use the printer's G-code tag format so the processor can classify wipe tower filament usage.
    GCodeProcessor::s_IsBBLPrinter = is_BBL_printer();

    m_wipe_tower_data.clear();

    // BBS
    const unsigned int number_of_extruders = (unsigned int)(m_config.filament_colour.values.size());

    const bool is_wipe_tower_type2 = this->wipe_tower_type() == WipeTowerType::Type2;
    // Let the ToolOrdering class know there will be initial priming extrusions at the start of the print.
    m_wipe_tower_data.tool_ordering = ToolOrdering(*this, (unsigned int) -1, is_wipe_tower_type2);
    m_wipe_tower_data.tool_ordering.sort_and_build_data(*this, (unsigned int)-1, is_wipe_tower_type2);

    if (!m_wipe_tower_data.tool_ordering.has_wipe_tower())
        // Don't generate any wipe tower.
        return;

    // Orca: validate() leaves the layering unchecked when only the support could change filaments, since
    // it cannot know before slicing whether there is any support. Now that there are tool changes, check it.
    if (! this->wipe_tower_certain_before_slicing())
        if (StringObjectException error = this->validate_wipe_tower_layering(); ! error.string.empty())
            throw Slic3r::SlicingError(error.string, error.object ? error.object->id().id : 0);

    // Check whether there are any layers in m_tool_ordering, which are marked with has_wipe_tower,
    // they print neither object, nor support. Each such layer needs a virtual support layer
    // counterpart in m_objects.front() so that GCode::collect_layers_to_print picks it up and the
    // wipe tower G-code is actually emitted for that z. Such layers appear in two scenarios:
    //   - above the raft, between raft top and the first real object layer
    //     (see https://github.com/prusa3d/PrusaSlicer/issues/607);
    //   - between two real wipe-tower layers, when one object is fully floating above another and
    //     the support_top_z_distance / support_bottom_z_distance gap leaves interior z values with
    //     neither object nor support (continuity fill in ToolOrdering::fill_wipe_tower_partitions).
    // The previous implementation only handled the first contiguous run starting at the first
    // virtual layer, which made the second scenario silently produce empty wipe-tower layers.
    {
        auto &support_layers = m_objects.front()->support_layers();
        auto it_layer = support_layers.begin();
        const size_t idx_end = m_wipe_tower_data.tool_ordering.layer_tools().size();
        for (size_t i = 0; i < idx_end; ++ i) {
            LayerTools &lt = const_cast<LayerTools&>(m_wipe_tower_data.tool_ordering.layer_tools()[i]);
            if (! (lt.has_wipe_tower && ! lt.has_object && ! lt.has_support))
                continue;
            while (it_layer != support_layers.end() && (*it_layer)->print_z + EPSILON < lt.print_z)
                ++ it_layer;
            if (it_layer != support_layers.end() && std::abs((*it_layer)->print_z - lt.print_z) < EPSILON) {
                lt.has_support = true;
                ++ it_layer;
                continue;
            }
            lt.has_support = true;
            double height = lt.print_z - (i == 0 ? 0. : m_wipe_tower_data.tool_ordering.layer_tools()[i-1].print_z);
            //FIXME the support layer ID is set to -1, as Vojtech hopes it is not being used anyway.
            it_layer = m_objects.front()->insert_support_layer(it_layer, -1, 0, height, lt.print_z, lt.print_z - 0.5 * height);
            ++ it_layer;
        }
    }
    this->throw_if_canceled();

    if (!is_wipe_tower_type2) {
        // in BBL machine, wipe tower is only use to prime extruder. So just use a global wipe volume.
        WipeTower wipe_tower(m_config, m_plate_index, m_origin, m_wipe_tower_data.tool_ordering.first_extruder(),
                             m_wipe_tower_data.tool_ordering.empty() ? 0.f : m_wipe_tower_data.tool_ordering.back().print_z, m_wipe_tower_data.tool_ordering.all_extruders());
        // Orca: the tower's first-layer flow follows the user's first-layer flow ratio (BBS reads
        // its initial_layer_flow_ratio here — STUDIO-14254; first_layer_flow_ratio is Orca's analog,
        // default 1.0 in both). Honor the set_other_flow_ratios gate that governs the option
        // everywhere else.
        wipe_tower.set_first_layer_flow_ratio(m_default_object_config.set_other_flow_ratios
                                                  ? float(m_default_region_config.first_layer_flow_ratio)
                                                  : 1.f);
        wipe_tower.set_has_tpu_filament(this->has_tpu_filament());
        // Per-layer filament->nozzle grouping. sort_and_build_data() above publishes it on the Print
        // for by-layer prints; by-object prints publish only later (psSkirtBrim), so fall back to the
        // ToolOrdering's own copy there. set_extruder() below dereferences it, so it must be set first.
        auto print_group_result = get_layered_nozzle_group_result();
        const MultiNozzleUtils::LayeredNozzleGroupResult &nozzle_group_result =
            print_group_result ? *print_group_result : m_wipe_tower_data.tool_ordering.get_layered_nozzle_group_result();
        wipe_tower.set_nozzle_group_result(nozzle_group_result);
        {
            // Orca: acceleration options are object-scope (PrintConfig members in BBS), so resolve
            // the per-variant columns here; initial_layer_travel_acceleration is FloatOrPercent
            // over travel_acceleration and needs the full config to resolve.
            std::vector<double> first_layer_travel_accels;
            for (size_t i = 0; i < m_config.initial_layer_travel_acceleration.values.size(); ++i)
                first_layer_travel_accels.emplace_back(m_full_print_config.get_abs_value_at("initial_layer_travel_acceleration", i));
            wipe_tower.set_accelerations(m_default_object_config.default_acceleration.values,
                                         m_default_object_config.initial_layer_acceleration.values,
                                         m_default_object_config.travel_acceleration.values,
                                         first_layer_travel_accels);
        }
        // Feed the has_filament_switcher device flag (develop-only dynamic key, read defensively from
        // the full config — no shipping profile sets it) and the shared printable bed used by the PETG
        // pre-extrusion offset clamp. Both are inert unless has_filament_switcher is set.
        {
            const ConfigOptionBool* hfs = m_full_print_config.option<ConfigOptionBool>("has_filament_switcher");
            wipe_tower.set_has_filament_switcher(hfs && hfs->value);
        }
        wipe_tower.set_shared_print_bed(this->get_extruder_shared_printable_polygon());
        // Set the extruder & material properties at the wipe tower object.
        for (size_t i = 0; i < number_of_extruders; ++i)
            wipe_tower.set_extruder(i, m_config);

        // BBS: remove priming logic
        // m_wipe_tower_data.priming = Slic3r::make_unique<std::vector<WipeTower::ToolChangeResult>>(
        //    wipe_tower.prime((float)this->skirt_first_layer_height(), m_wipe_tower_data.tool_ordering.all_extruders(), false));

        std::set<int> used_filament_ids;

        // Lets go through the wipe tower layers and determine pairs of extruder changes for each
        // to pass to wipe_tower (so that it can use it for planning the layout of the tower)
        {
        // Get wiping matrix to get number of extruders and convert vector<double> to vector<float>:
        bool               is_mutli_extruder = m_config.nozzle_diameter.values.size() > 1;
        size_t nozzle_nums = m_config.nozzle_diameter.values.size();
        using FlushMatrix = std::vector<std::vector<float>>;
        std::vector<FlushMatrix> multi_extruder_flush;
        for (size_t nozzle_id = 0; nozzle_id < nozzle_nums; ++nozzle_id) {
            std::vector<float> flush_matrix(cast<float>(get_flush_volumes_matrix(m_config.flush_volumes_matrix.values, nozzle_id, nozzle_nums)));
            std::vector<std::vector<float>> wipe_volumes;
            for (unsigned int i = 0; i < number_of_extruders; ++i)
                wipe_volumes.push_back(std::vector<float>(flush_matrix.begin() + i * number_of_extruders, flush_matrix.begin() + (i + 1) * number_of_extruders));

            multi_extruder_flush.emplace_back(wipe_volumes);
        }

        // Per-carousel-slot purge tracking via NozzleStatusRecorder (BBS pattern); the layered
        // group result set on the tower above resolves each filament to its nozzle slot per layer.
        MultiNozzleUtils::NozzleStatusRecorder nozzle_recorder;

        std::vector<int>filament_maps = get_filament_maps();
        int layer_idx = -1;

        unsigned int current_filament_id = m_wipe_tower_data.tool_ordering.first_extruder();
        // Initialize NozzleStatusRecorder with the first filament's carousel slot
        {
            auto nozzle = nozzle_group_result.get_nozzle_for_filament(current_filament_id, layer_idx);
            if (nozzle)
                nozzle_recorder.set_nozzle_status(nozzle->group_id, current_filament_id, nozzle->extruder_id);
        }

        for (auto& layer_tools : m_wipe_tower_data.tool_ordering.layer_tools()) { // for all layers
            ++layer_idx;

            if (!layer_tools.has_wipe_tower) continue;
            bool first_layer = &layer_tools == &m_wipe_tower_data.tool_ordering.front();
            wipe_tower.plan_toolchange((float)layer_tools.wipe_tower_print_z, (float)layer_tools.wipe_tower_layer_height, current_filament_id, current_filament_id);

            used_filament_ids.insert(layer_tools.extruders.begin(), layer_tools.extruders.end());

            for (const auto filament_id : layer_tools.extruders) {
                if (filament_id == current_filament_id)
                    continue;

                float volume_to_purge = 0;

                // Per-carousel-slot purge tracking via NozzleStatusRecorder
                {
                    auto nozzle_info = nozzle_group_result.get_nozzle_for_filament(filament_id, layer_idx);
                    if (nozzle_info) {
                        int extruder_id = nozzle_info->extruder_id;
                        int nozzle_id   = nozzle_info->group_id;
                        int prev_nozzle_filament = nozzle_recorder.get_filament_in_nozzle(nozzle_id);

                        if (!nozzle_recorder.is_nozzle_empty(nozzle_id) &&
                            static_cast<int>(filament_id) != prev_nozzle_filament) {
                            volume_to_purge = multi_extruder_flush[extruder_id][prev_nozzle_filament][filament_id];
                            // Fast purge mode uses flush_multiplier_fast; Default is inert.
                            float flush_multiplier = (m_config.prime_volume_mode == PrimeVolumeMode::pvmFast)
                                ? m_config.flush_multiplier_fast.get_at(extruder_id)
                                : m_config.flush_multiplier.get_at(extruder_id);
                            volume_to_purge *= flush_multiplier;
                            volume_to_purge = layer_tools.wiping_extrusions().mark_wiping_extrusions(
                                *this, current_filament_id, filament_id, volume_to_purge);
                        }
                        nozzle_recorder.set_nozzle_status(nozzle_id, filament_id, extruder_id);
                    }
                }

                //During the filament change, the extruder will extrude an extra length of grab_length for the corresponding detection, so the purge can reduce this length.
                int grab_extruder_id = filament_maps[filament_id] - 1;
                float grab_purge_volume = m_config.grab_length.get_at(grab_extruder_id) * 2.4; //(diameter/2)^2*PI=2.4
                volume_to_purge = std::max(0.f, volume_to_purge - grab_purge_volume);

                // Prime volume per-filament: the tower now picks extruder-change vs nozzle-change
                // (carousel) internally per plan layer, so pass both candidates (BBS pattern).
                float wipe_volume_ec = filament_id < m_config.filament_prime_volume.values.size()
                    ? m_config.filament_prime_volume.values[filament_id]
                    : (float) m_config.prime_volume;
                float wipe_volume_nc = filament_id < m_config.filament_prime_volume_nc.values.size()
                    ? m_config.filament_prime_volume_nc.values[filament_id]
                    : (float) m_config.prime_volume;
                if (m_config.prime_volume_mode == PrimeVolumeMode::pvmSaving) {
                    wipe_volume_ec = 15.f;
                    wipe_volume_nc = 15.f;
                }

                wipe_tower.plan_toolchange((float)layer_tools.wipe_tower_print_z, (float)layer_tools.wipe_tower_layer_height, current_filament_id, filament_id,
                    wipe_volume_ec, wipe_volume_nc, volume_to_purge);
                current_filament_id = filament_id;
            }
            layer_tools.wiping_extrusions().ensure_perimeters_infills_order(*this);

            // if enable timelapse, slice all layer
            if (m_config.enable_wrapping_detection || enable_timelapse_print()) {
                if (layer_tools.wipe_tower_partitions == 0) wipe_tower.set_last_layer_extruder_fill(false);
                continue;
            }

            if (&layer_tools == &m_wipe_tower_data.tool_ordering.back() || (&layer_tools + 1)->wipe_tower_partitions == 0)
                break;
        }
        }

        wipe_tower.set_used_filament_ids(std::vector<int>(used_filament_ids.begin(), used_filament_ids.end()));

        std::vector<int> categories;
        for (size_t i = 0; i < m_config.filament_adhesiveness_category.values.size(); ++i) {
            categories.push_back(m_config.filament_adhesiveness_category.get_at(i));
        }
        wipe_tower.set_filament_categories(categories);

        // Generate the wipe tower layers.
        m_wipe_tower_data.tool_changes.reserve(m_wipe_tower_data.tool_ordering.layer_tools().size());
        wipe_tower.generate_new(m_wipe_tower_data.tool_changes);
        m_wipe_tower_data.depth      = wipe_tower.get_depth();
        m_wipe_tower_data.width      = wipe_tower.width();
        m_wipe_tower_data.brim_width = wipe_tower.get_brim_width();
        m_wipe_tower_data.bbx = wipe_tower.get_bbx();
        m_wipe_tower_data.rib_offset = wipe_tower.get_rib_offset();

        // Unload the current filament over the purge tower.
        coordf_t layer_height = m_objects.front()->config().layer_height.value;
        bool generate_final_purge = true;
        if (m_wipe_tower_data.tool_ordering.back().wipe_tower_partitions > 0) {
            // The wipe tower goes up to the last layer of the print.
            if (wipe_tower.layer_finished()) {
                // The wipe tower is printed to the top of the print and it has no space left for the final extruder purge.
                // Lift Z to the next layer.
                wipe_tower.set_layer(float(m_wipe_tower_data.tool_ordering.back().print_z + layer_height), float(layer_height), 0, false,
                                     true);
            } else {
                // There is yet enough space at this layer of the wipe tower for the final purge.
            }
        } else {
            // The wipe tower does not reach the last print layer.
            // Skip final purge to avoid generating purge lines in mid-air.
            assert(m_wipe_tower_data.tool_ordering.back().wipe_tower_partitions == 0);
            generate_final_purge = false;
        }
        m_wipe_tower_data.final_purge = generate_final_purge
            ? Slic3r::make_unique<WipeTower::ToolChangeResult>(wipe_tower.tool_change((unsigned int)(-1)))
            : Slic3r::make_unique<WipeTower::ToolChangeResult>();

        m_wipe_tower_data.used_filament         = wipe_tower.get_used_filament();
        m_wipe_tower_data.number_of_toolchanges = wipe_tower.get_number_of_toolchanges();
        m_wipe_tower_data.construct_mesh(wipe_tower.width(), wipe_tower.get_depth(), wipe_tower.get_height(), wipe_tower.get_brim_width(), config().wipe_tower_wall_type.value == WipeTowerWallType::wtwRib,
                                         wipe_tower.get_rib_width(), wipe_tower.get_rib_length(), config().wipe_tower_fillet_wall.value);
        const Vec3d origin                      = this->get_plate_origin();
        m_fake_wipe_tower.rib_offset = wipe_tower.get_rib_offset();
        m_fake_wipe_tower.set_fake_extrusion_data(wipe_tower.position() + m_fake_wipe_tower.rib_offset, wipe_tower.width(), wipe_tower.get_height(), wipe_tower.get_layer_height(),
                                                  m_wipe_tower_data.depth,
                                                  m_wipe_tower_data.brim_width, {scale_(origin.x()), scale_(origin.y())});
        m_fake_wipe_tower.outer_wall = wipe_tower.get_outer_wall();
    } else {
        // Get wiping matrix to get number of extruders and convert vector<double> to vector<float>:
        std::vector<float> flush_matrix(cast<float>(m_config.flush_volumes_matrix.values));
        // Extract purging volumes for each extruder pair:
        std::vector<std::vector<float>> wipe_volumes;
        for (unsigned int i = 0; i<number_of_extruders; ++i)
            wipe_volumes.push_back(std::vector<float>(flush_matrix.begin()+i*number_of_extruders, flush_matrix.begin()+(i+1)*number_of_extruders));

        // Orca: itertate over wipe_volumes and change the non-zero values to the prime_volume
        if ((!m_config.purge_in_prime_tower || !m_config.single_extruder_multi_material) && is_wipe_tower_type2) {
            for (unsigned int i = 0; i < number_of_extruders; ++i) {
                for (unsigned int j = 0; j < number_of_extruders; ++j) {
                    if (wipe_volumes[i][j] > 0) {
                        wipe_volumes[i][j] = m_config.prime_volume;
                    }
                }
            }
        }
        // Initialize the wipe tower.
        WipeTower2 wipe_tower(m_config, m_default_region_config, m_plate_index, m_origin, wipe_volumes,
                              m_wipe_tower_data.tool_ordering.first_extruder());

        // wipe_tower.set_retract();
        // wipe_tower.set_zhop();

        // Set the extruder & material properties at the wipe tower object.
        for (size_t i = 0; i < number_of_extruders; ++i)
            wipe_tower.set_extruder(i, m_config);

        m_wipe_tower_data.priming = Slic3r::make_unique<std::vector<WipeTower::ToolChangeResult>>(
            wipe_tower.prime((float)this->skirt_first_layer_height(), m_wipe_tower_data.tool_ordering.all_extruders(), false));

        // Lets go through the wipe tower layers and determine pairs of extruder changes for each
        // to pass to wipe_tower (so that it can use it for planning the layout of the tower)
        {
            unsigned int current_extruder_id = m_wipe_tower_data.tool_ordering.all_extruders().back();
            for (auto &layer_tools : m_wipe_tower_data.tool_ordering.layer_tools()) { // for all layers
                if (!layer_tools.has_wipe_tower)
                    continue;
                bool first_layer = &layer_tools == &m_wipe_tower_data.tool_ordering.front();
                wipe_tower.plan_toolchange((float) layer_tools.wipe_tower_print_z, (float) layer_tools.wipe_tower_layer_height, current_extruder_id,
                                           current_extruder_id, false);
                for (const auto extruder_id : layer_tools.extruders) {
                    if ((first_layer && extruder_id == m_wipe_tower_data.tool_ordering.all_extruders().back()) || extruder_id !=
                        current_extruder_id) {
                        float volume_to_wipe = m_config.prime_volume;
                        if (m_config.purge_in_prime_tower && m_config.single_extruder_multi_material) {
                            volume_to_wipe = wipe_volumes[current_extruder_id][extruder_id]; // total volume to wipe after this toolchange
                            volume_to_wipe *= m_config.flush_multiplier.get_at(0);
                            // Not all of that can be used for infill purging:
                            volume_to_wipe -= (float) m_config.filament_minimal_purge_on_wipe_tower.get_at(extruder_id);

                            // try to assign some infills/objects for the wiping:
                            volume_to_wipe = layer_tools.wiping_extrusions().mark_wiping_extrusions(*this, current_extruder_id, extruder_id,
                                                                                                    volume_to_wipe);

                            // add back the minimal amount toforce on the wipe tower:
                            volume_to_wipe += (float) m_config.filament_minimal_purge_on_wipe_tower.get_at(extruder_id);
                        }

                        // request a toolchange at the wipe tower with at least volume_to_wipe purging amount
                        wipe_tower.plan_toolchange((float) layer_tools.wipe_tower_print_z, (float) layer_tools.wipe_tower_layer_height,
                                                   current_extruder_id, extruder_id, volume_to_wipe);
                        current_extruder_id = extruder_id;
                    }
                }
                layer_tools.wiping_extrusions().ensure_perimeters_infills_order(*this);
                if (&layer_tools == &m_wipe_tower_data.tool_ordering.back() || (&layer_tools + 1)->wipe_tower_partitions == 0)
                    break;
            }
        }

        // Generate the wipe tower layers.
        m_wipe_tower_data.tool_changes.reserve(m_wipe_tower_data.tool_ordering.layer_tools().size());
        wipe_tower.generate(m_wipe_tower_data.tool_changes);
        m_wipe_tower_data.depth             = wipe_tower.get_depth();
        m_wipe_tower_data.width             = wipe_tower.width();
        m_wipe_tower_data.z_and_depth_pairs = wipe_tower.get_z_and_depth_pairs();
        m_wipe_tower_data.brim_width        = wipe_tower.get_brim_width();
        m_wipe_tower_data.height            = wipe_tower.get_wipe_tower_height();
        m_wipe_tower_data.bbx               = wipe_tower.get_bbx();
        m_wipe_tower_data.rib_offset        = wipe_tower.get_rib_offset();

        // Unload the current filament over the purge tower.
        coordf_t layer_height = m_objects.front()->config().layer_height.value;
        bool generate_final_purge = true;
        if (m_wipe_tower_data.tool_ordering.back().wipe_tower_partitions > 0) {
            // The wipe tower goes up to the last layer of the print.
            if (wipe_tower.layer_finished()) {
                // The wipe tower is printed to the top of the print and it has no space left for the final extruder purge.
                // Lift Z to the next layer.
                wipe_tower.set_layer(float(m_wipe_tower_data.tool_ordering.back().print_z + layer_height), float(layer_height), 0, false,
                                     true);
            } else {
                // There is yet enough space at this layer of the wipe tower for the final purge.
            }
        } else if (m_config.single_extruder_multi_material) {
            // The tower stops below the last print layer, but a single-extruder MMU still has to unload the last
            // filament. Unload at the object's top layer so the nozzle doesn't descend into the part on its way
            // to the tower.
            wipe_tower.set_layer(float(m_wipe_tower_data.tool_ordering.back().print_z), float(layer_height), 0, false, true);
        } else {
            // The wipe tower does not reach the last print layer and nothing needs unloading: without SEMM the
            // final purge only rams, with no retraction or parking, so it would just extrude in mid-air.
            // Skip final purge to avoid generating purge lines in mid-air.
            generate_final_purge = false;
        }
        m_wipe_tower_data.final_purge = generate_final_purge
            ? Slic3r::make_unique<WipeTower::ToolChangeResult>(wipe_tower.tool_change((unsigned int)(-1)))
            : Slic3r::make_unique<WipeTower::ToolChangeResult>();

        m_wipe_tower_data.used_filament         = wipe_tower.get_used_filament();
        m_wipe_tower_data.number_of_toolchanges = wipe_tower.get_number_of_toolchanges();
        // Only a cone wall prints the stabilization cone, whatever cone angle the config holds.
        const float cone_angle = config().wipe_tower_wall_type.value == WipeTowerWallType::wtwCone ?
                                     static_cast<float>(config().wipe_tower_cone_angle.value) : 0.f;
        m_wipe_tower_data.construct_mesh(wipe_tower.width(), wipe_tower.get_depth(),
                                         wipe_tower.get_wipe_tower_height(), wipe_tower.get_brim_width(),
                                         config().wipe_tower_wall_type.value == WipeTowerWallType::wtwRib,
                                         wipe_tower.get_rib_width(), wipe_tower.get_rib_length(),
                                         config().wipe_tower_fillet_wall.value, cone_angle);
        const Vec3d origin                      = this->get_plate_origin();
        // FakeWipeTower::pos is a bed-frame translation applied after rotation
        // (getFakeExtrusionPathsFromWipeTower2 rotates about the local origin), so the
        // tower-local rib offset must be rotated into the bed frame first.
        m_fake_wipe_tower.rib_offset = Eigen::Rotation2Df(Geometry::deg2rad((float)config().wipe_tower_rotation_angle.value)) *
                                       wipe_tower.get_rib_offset();
        m_fake_wipe_tower.set_fake_extrusion_data(wipe_tower.position() + m_fake_wipe_tower.rib_offset, wipe_tower.width(), wipe_tower.get_wipe_tower_height(),
                                                  config().initial_layer_print_height, m_wipe_tower_data.depth,
                                                  m_wipe_tower_data.z_and_depth_pairs, m_wipe_tower_data.brim_width,
                                                  config().wipe_tower_rotation_angle, cone_angle,
                                                  {scale_(origin.x()), scale_(origin.y())});
    }

    // The clamps and checks above work from estimates; re-test the exact generated footprint
    // so an off-plate tower fails with a clear error instead of exporting unprintable G-code
    // (validate() only sees the mesh on its next run).
    if (m_wipe_tower_data.wipe_tower_mesh_data) {
        Polygon footprint = m_wipe_tower_data.wipe_tower_mesh_data->bottom; // includes brim and rib offset
        footprint.rotate(Geometry::deg2rad(m_config.wipe_tower_rotation_angle.value));
        footprint.translate(Point(scale_(m_config.wipe_tower_x.get_at(m_plate_index)),
                                  scale_(m_config.wipe_tower_y.get_at(m_plate_index))));
        const Polygons printable_polys = this->get_extruder_shared_printable_polygon();
        if (!printable_polys.empty() && !diff(Polygons{footprint}, printable_polys).empty()) {
            const BoundingBox fp = get_extents(footprint);
            const BoundingBox pr = get_extents(printable_polys);
            BOOST_LOG_TRIVIAL(error) << boost::format("wipe tower footprint [%1%,%2%]-[%3%,%4%] leaves printable [%5%,%6%]-[%7%,%8%]") %
                unscaled(fp.min.x()) % unscaled(fp.min.y()) % unscaled(fp.max.x()) % unscaled(fp.max.y()) %
                unscaled(pr.min.x()) % unscaled(pr.min.y()) % unscaled(pr.max.x()) % unscaled(pr.max.y());
            throw Slic3r::SlicingError(L("Prime tower is partially outside the printable area, and it cannot be printed.\n"));
        }
        // The cutter/purge corner is a physical obstacle — the brim must stay out like the body.
        if (!intersection(get_bed_excluded_area(m_config), Polygons{footprint}).empty())
            throw Slic3r::SlicingError(L("Prime tower is too close to an exclusion area, and collisions will be caused.\n"));
    }

    // A layer that also prints the prime tower is not spiralized, so a spiral vase height range
    // loses its spiral on these layers. Without sparse layers the tower is printed on the layers
    // with a filament change only.
    if (! m_config.spiral_mode.value && ! m_config.wipe_tower_no_sparse_layers.value && this->has_spiral_mode()) {
        std::vector<float> tower_zs;
        for (const std::vector<WipeTower::ToolChangeResult> &layer_changes : m_wipe_tower_data.tool_changes)
            for (const WipeTower::ToolChangeResult &change : layer_changes)
                if (! change.gcode.empty())
                    tower_zs.emplace_back(change.print_z);
        for (const PrintObject *object : m_objects) {
            const bool affected = std::any_of(object->layers().begin(), object->layers().end(), [&tower_zs](const Layer *layer) {
                return layer->any_spiral_vase_active() &&
                       std::any_of(tower_zs.begin(), tower_zs.end(), [layer](float z) { return std::abs(z - layer->print_z) < EPSILON; });
            });
            if (affected)
                this->active_step_add_warning(
                    PrintStateBase::WarningLevel::NON_CRITICAL,
                    // TRN %1% is the object name.
                    Slic3r::format(_u8L("The prime tower is printed at the height of a spiral vase height range of the object %1%. "
                                        "These layers will not print as a continuous spiral."),
                                   object->model_object()->name));
        }
    }
}

ExtrusionLayers FakeWipeTower::getTrueExtrusionLayersFromWipeTower() const
{
    ExtrusionLayers wtels;
    wtels.type = ExtrusionLayersType::WIPE_TOWER;

    //ORCA: Fallback for WipeTower2 if outer_wall is empty
    if (outer_wall.empty()) {
        auto fake_paths = getFakeExtrusionPathsFromWipeTower2();
        float current_z = 0.f;
        for (auto& layer_paths : fake_paths) {
            if (layer_paths.empty()) continue;
            ExtrusionLayer el;
            float lh = layer_paths.front().height;
            el.height = lh;
            el.bottom_z = current_z;
            el.layer = nullptr;
            el.paths = std::move(layer_paths);
            wtels.push_back(std::move(el));
            current_z += lh;
        }
        return wtels;
    }

    std::vector<float> layer_heights;
    layer_heights.reserve(outer_wall.size());
    auto pre = outer_wall.begin();
    for (auto it = outer_wall.begin(); it != outer_wall.end(); ++it) {
        if (it == outer_wall.begin())
            layer_heights.push_back(it->first);
        else {
            layer_heights.push_back(it->first - pre->first);
            ++pre;
        }
    }
    Point trans = {scale_(pos.x()), scale_(pos.y())};
    for (auto it = outer_wall.begin(); it != outer_wall.end(); ++it) {
        int            index = std::distance(outer_wall.begin(), it);
        ExtrusionLayer el;
        ExtrusionPaths paths;
        paths.reserve(it->second.size());
        for (auto &polyline : it->second) {
            ExtrusionPath path(ExtrusionRole::erWipeTower, 0.0, 0.0, layer_heights[index]);
            path.polyline = Polyline3(polyline);
            Point3 trans3(trans, 0);
            for (auto &p : path.polyline.points) p += trans3;
            paths.push_back(path);
        }
        el.paths    = std::move(paths);
        el.bottom_z = it->first - layer_heights[index];
        el.layer    = nullptr;
        wtels.push_back(el);
    }
    return wtels;
}
void WipeTowerData::construct_mesh(float width, float depth, float height, float brim_width, bool is_rib_wipe_tower, float rib_width, float rib_length,bool fillet_wall, float cone_angle)
{
    wipe_tower_mesh_data = WipeTowerMeshData{};
    float first_layer_height=0.08; //brim height
    if (width < EPSILON || depth < EPSILON || height < EPSILON) return;
    if (cone_angle > EPSILON && (!is_rib_wipe_tower || rib_length < EPSILON)) {
        // Cone tower: the base bulges past the body box; this bottom polygon feeds the
        // containment checks, so it must carry the bulge and the brim (cone not lofted).
        wipe_tower_mesh_data->real_wipe_tower_mesh = make_cube(width, depth, height);
        wipe_tower_mesh_data->bottom               = WipeTower2::cone_base_polygon(width, depth, height, cone_angle);
        auto brim_bottom                           = offset(wipe_tower_mesh_data->bottom, scaled(brim_width));
        if (!brim_bottom.empty())
            wipe_tower_mesh_data->bottom = brim_bottom.front();
        wipe_tower_mesh_data->real_brim_mesh = WipeTower::its_make_rib_brim(wipe_tower_mesh_data->bottom, first_layer_height);
    } else if (!is_rib_wipe_tower || rib_length < EPSILON) {
        wipe_tower_mesh_data->real_wipe_tower_mesh = make_cube(width, depth, height);
        wipe_tower_mesh_data->real_brim_mesh       = make_cube(width + 2 * brim_width, depth + 2 * brim_width, first_layer_height);
        wipe_tower_mesh_data->real_brim_mesh.translate({-brim_width, -brim_width, 0});
        wipe_tower_mesh_data->bottom = {scaled(Vec2f{-brim_width, -brim_width}), scaled(Vec2f{width + brim_width, -brim_width}),
                                        scaled(Vec2f{width + brim_width, depth + brim_width}), scaled(Vec2f{-brim_width, depth + brim_width})};
    } else {
        wipe_tower_mesh_data->real_wipe_tower_mesh = WipeTower::its_make_rib_tower(width, depth, height, rib_length, rib_width, fillet_wall);
        wipe_tower_mesh_data->bottom               = WipeTower::rib_section(width, depth, rib_length, rib_width, fillet_wall);
        auto brim_bottom                           = offset(wipe_tower_mesh_data->bottom, scaled(brim_width));
        if (!brim_bottom.empty())
            wipe_tower_mesh_data->bottom               = brim_bottom.front();
        wipe_tower_mesh_data->real_brim_mesh       = WipeTower::its_make_rib_brim(wipe_tower_mesh_data->bottom, first_layer_height);
        wipe_tower_mesh_data->real_wipe_tower_mesh.translate(Vec3f(rib_offset[0], rib_offset[1],0));
        wipe_tower_mesh_data->real_brim_mesh.translate(Vec3f(rib_offset[0], rib_offset[1], 0));
        wipe_tower_mesh_data->bottom.translate(scaled(Vec2f(rib_offset[0], rib_offset[1])));
    }
    //wipe_tower_mesh_data->real_wipe_tower_mesh.write_ascii("../wipe_tower_mesh.obj");
   //wipe_tower_mesh_data->real_brim_mesh.write_ascii("../wipe_tower_brim_mesh.obj");
}

} // namespace Slic3r

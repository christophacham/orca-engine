#include "Layer.hpp"
#include "ClipperUtils.hpp"
#include "Polygon.hpp"
#include "Point.hpp"
#include "ExPolygon.hpp"
#include "ExtrusionEntity.hpp"
#include "ExtrusionEntityCollection.hpp"
#include "Exception.hpp"
#include "Flow.hpp"
#include "Polyline.hpp"
#include "Print.hpp"
#include "PrintConfig.hpp"
#include "ShortestPath.hpp"
#include "SVG.hpp"
#include "BoundingBox.hpp"
#include "Surface.hpp"
#include "SurfaceCollection.hpp"
#include "libslic3r.h"
#include "Utils.hpp"

#include <algorithm>
#include <boost/log/trivial.hpp>
#include <vector>
#include <cstddef>
#include <utility>
#include <cassert>
#include <cmath>
#include <map>
#include <numeric>
#include "Config.hpp"
#include "MultiMaterialSegmentation.hpp"
#include "ObjectID.hpp"

namespace Slic3r {

Layer::~Layer()
{
    this->lower_layer = this->upper_layer = nullptr;
    for (LayerRegion *region : m_regions)
        delete region;
    m_regions.clear();
}

// Test whether whether there are any slices assigned to this layer.
bool Layer::empty() const
{
	for (const LayerRegion *layerm : m_regions)
        if (layerm != nullptr && ! layerm->slices.empty())
            // Non empty layer.
            return false;
    return true;
}

LayerRegion* Layer::add_region(const PrintRegion *print_region)
{
    m_regions.emplace_back(new LayerRegion(this, print_region));
    return m_regions.back();
}

bool LayerRegion::is_spiral_vase_active() const
{
    const PrintConfig       &print_config  = this->layer()->object()->print()->config();
    const PrintRegionConfig &region_config = this->region().config();
    if (print_config.spiral_mode)
        return this->layer()->id() >= size_t(region_config.bottom_shell_layers.value) &&
               this->layer()->print_z >= region_config.bottom_shell_thickness - EPSILON;
    if (!region_config.range_spiral_mode)
        return false;

    const PrintObjectRegions *shared_regions = this->layer()->object()->shared_regions();
    if (shared_regions == nullptr)
        return false;

    // Native height modifiers select regions at the slicing plane, not at the
    // layer's upper extrusion height. These differ by half a layer height.
    const double z = this->layer()->slice_z;
    for (const PrintObjectRegions::LayerRangeRegions &layer_range : shared_regions->layer_ranges) {
        if (!layer_z_in_height_range(z, layer_range.layer_height_range))
            continue;
        if (!dynamic_config_range_spiral_mode(layer_range.config))
            continue;
        // Other bands may have a different PrintRegion (for example a different
        // entry flow). Empty regions from those bands must not supply parameters.
        for (const auto &volume_region : layer_range.volume_regions)
            if (volume_region.region == &this->region())
                return true;
    }
    return false;
}

bool Layer::any_spiral_vase_active() const
{
    for (const LayerRegion *layerm : m_regions)
        if (layerm->is_spiral_vase_active())
            return true;
    return false;
}

// merge all regions' slices to get islands
void Layer::make_slices()
{
    ExPolygons slices;
    if (m_regions.size() == 1) {
        // optimization: if we only have one region, take its slices
        slices = to_expolygons(m_regions.front()->slices.surfaces);
    } else {
        Polygons slices_p;
        for (LayerRegion *layerm : m_regions)
            polygons_append(slices_p, to_polygons(layerm->slices.surfaces));
        slices = union_safety_offset_ex(slices_p);
    }

    this->lslices.clear();
    this->lslices.reserve(slices.size());

    // prepare ordering points
    Points ordering_points;
    ordering_points.reserve(slices.size());
    for (const ExPolygon &ex : slices)
        ordering_points.push_back(ex.contour.first_point());

    // sort slices
    std::vector<Points::size_type> order = chain_points(ordering_points);

    // populate slices vector
    for (size_t i : order)
        this->lslices.emplace_back(std::move(slices[i]));
}

static inline bool layer_needs_raw_backup(const Layer *layer)
{
    // BBS: backup raw slice for generating support
    //return ! (layer->regions().size() == 1 && (layer->id() > 0 || layer->object()->config().elefant_foot_compensation.value == 0));
    return true;
}

void Layer::backup_untyped_slices()
{
    if (layer_needs_raw_backup(this)) {
        for (LayerRegion *layerm : m_regions)
            layerm->raw_slices = to_expolygons(layerm->slices.surfaces);
    } else {
        assert(m_regions.size() == 1);
        m_regions.front()->raw_slices.clear();
    }
}

void Layer::restore_untyped_slices()
{
    if (layer_needs_raw_backup(this)) {
        for (LayerRegion *layerm : m_regions)
            layerm->slices.set(layerm->raw_slices, stInternal);
    } else {
        assert(m_regions.size() == 1);
        m_regions.front()->slices.set(this->lslices, stInternal);
    }
}

// Similar to Layer::restore_untyped_slices()
// To improve robustness of detect_surfaces_type() when reslicing (working with typed slices), see GH issue #7442.
// Only resetting layerm->slices if Slice::extra_perimeters is always zero or it will not be used anymore
// after the perimeter generator.
void Layer::restore_untyped_slices_no_extra_perimeters()
{
    if (layer_needs_raw_backup(this)) {
        for (LayerRegion *layerm : m_regions)
            //BBS: remove extra_perimeters. Always false
        	//if (! layerm->region().config().extra_perimeters.value)
            	layerm->slices.set(layerm->raw_slices, stInternal);
    } else {
    	assert(m_regions.size() == 1);
    	LayerRegion *layerm = m_regions.front();
    	// This optimization is correct, as extra_perimeters are only reused by prepare_infill() with multi-regions.
        //if (! layerm->region().config().extra_perimeters.value)
        	layerm->slices.set(this->lslices, stInternal);
    }
}

ExPolygons Layer::merged(float offset_scaled) const
{
	assert(offset_scaled >= 0.f);
    // If no offset is set, apply EPSILON offset before union, and revert it afterwards.
	float offset_scaled2 = 0;
	if (offset_scaled == 0.f) {
		offset_scaled  = float(  EPSILON);
		offset_scaled2 = float(- EPSILON);
    }
    Polygons polygons;
	for (LayerRegion *layerm : m_regions) {
		const PrintRegionConfig &config = layerm->region().config();
		// Our users learned to bend Slic3r to produce empty volumes to act as subtracters. Only add the region if it is non-empty.
		if (config.bottom_shell_layers > 0 || config.top_shell_layers > 0 || config.sparse_infill_density > 0. || config.wall_loops > 0)
			append(polygons, offset(layerm->slices.surfaces, offset_scaled));
	}
    ExPolygons out = union_ex(polygons);
	if (offset_scaled2 != 0.f)
		out = offset_ex(out, offset_scaled2);
    return out;
}

bool Layer::is_perimeter_compatible(const Print& print, const PrintRegion& a, const PrintRegion& b)
{
    const PrintRegionConfig& config       = a.config();
    const PrintRegionConfig& other_config = b.config();

        return config.outer_wall_filament_id       == other_config.outer_wall_filament_id
		&& config.inner_wall_filament_id       == other_config.inner_wall_filament_id
		&& config.wall_loops                  == other_config.wall_loops
		&& config.wall_sequence               == other_config.wall_sequence
		&& config.is_infill_first             == other_config.is_infill_first
		&& config.inner_wall_speed.get_at(print.get_extruder_id(config.outer_wall_filament_id)) == other_config.inner_wall_speed.get_at(print.get_extruder_id(config.outer_wall_filament_id))
		&& config.outer_wall_speed.get_at(print.get_extruder_id(config.outer_wall_filament_id)) == other_config.outer_wall_speed.get_at(print.get_extruder_id(config.outer_wall_filament_id))
		&& config.small_perimeter_speed.get_at(print.get_extruder_id(config.outer_wall_filament_id)) == other_config.small_perimeter_speed.get_at(print.get_extruder_id(config.outer_wall_filament_id))
		&& config.small_support_perimeter_speed.get_at(print.get_extruder_id(config.outer_wall_filament_id)) == other_config.small_support_perimeter_speed.get_at(print.get_extruder_id(config.outer_wall_filament_id))
        && config.gap_infill_speed.get_at(print.get_extruder_id(config.outer_wall_filament_id)) == other_config.gap_infill_speed.get_at(print.get_extruder_id(config.outer_wall_filament_id))
        // Overhang walls print at the bridge speed, and partly overhanging walls at the overhang speeds.
        && config.bridge_speed.get_at(print.get_extruder_id(config.outer_wall_filament_id)) == other_config.bridge_speed.get_at(print.get_extruder_id(config.outer_wall_filament_id))
        && config.enable_overhang_speed.get_at(print.get_extruder_id(config.outer_wall_filament_id)) == other_config.enable_overhang_speed.get_at(print.get_extruder_id(config.outer_wall_filament_id))
        && config.overhang_1_4_speed.get_at(print.get_extruder_id(config.outer_wall_filament_id)) == other_config.overhang_1_4_speed.get_at(print.get_extruder_id(config.outer_wall_filament_id))
        && config.overhang_2_4_speed.get_at(print.get_extruder_id(config.outer_wall_filament_id)) == other_config.overhang_2_4_speed.get_at(print.get_extruder_id(config.outer_wall_filament_id))
        && config.overhang_3_4_speed.get_at(print.get_extruder_id(config.outer_wall_filament_id)) == other_config.overhang_3_4_speed.get_at(print.get_extruder_id(config.outer_wall_filament_id))
        && config.overhang_4_4_speed.get_at(print.get_extruder_id(config.outer_wall_filament_id)) == other_config.overhang_4_4_speed.get_at(print.get_extruder_id(config.outer_wall_filament_id))
        && config.slowdown_for_curled_perimeters.get_at(print.get_extruder_id(config.outer_wall_filament_id)) == other_config.slowdown_for_curled_perimeters.get_at(print.get_extruder_id(config.outer_wall_filament_id))
		&& config.inner_wall_volumetric_flow.get_at(print.get_extruder_id(config.outer_wall_filament_id)) == other_config.inner_wall_volumetric_flow.get_at(print.get_extruder_id(config.outer_wall_filament_id))
		&& config.outer_wall_volumetric_flow.get_at(print.get_extruder_id(config.outer_wall_filament_id)) == other_config.outer_wall_volumetric_flow.get_at(print.get_extruder_id(config.outer_wall_filament_id))
		&& config.gap_infill_volumetric_flow.get_at(print.get_extruder_id(config.outer_wall_filament_id)) == other_config.gap_infill_volumetric_flow.get_at(print.get_extruder_id(config.outer_wall_filament_id))
		&& config.bridge_volumetric_flow.get_at(print.get_extruder_id(config.outer_wall_filament_id)) == other_config.bridge_volumetric_flow.get_at(print.get_extruder_id(config.outer_wall_filament_id))
        && config.filter_out_gap_fill.value == other_config.filter_out_gap_fill.value
		&& config.detect_overhang_wall                   == other_config.detect_overhang_wall
		&& config.unsupported_wall_last                  == other_config.unsupported_wall_last
		&& config.overhang_reverse                       == other_config.overhang_reverse
		&& config.overhang_reverse_threshold             == other_config.overhang_reverse_threshold
		&& config.wall_direction                         == other_config.wall_direction
		&& config.opt_serialize("inner_wall_line_width") == other_config.opt_serialize("inner_wall_line_width")
		&& config.opt_serialize("outer_wall_line_width") == other_config.opt_serialize("outer_wall_line_width")
		&& config.detect_thin_wall                  == other_config.detect_thin_wall
		&& config.infill_wall_overlap              == other_config.infill_wall_overlap
        && config.top_bottom_infill_wall_overlap              == other_config.top_bottom_infill_wall_overlap
        // Orca: these flags directly change the effective wall count produced by the perimeter
        // generator. If two regions disagree on any of them, merging their slices into one shared make_perimeters
        // call would silently use the first region's flag for both.
        && config.only_one_wall_first_layer == other_config.only_one_wall_first_layer
        && config.only_one_wall_bottom      == other_config.only_one_wall_bottom
        && config.only_one_wall_top         == other_config.only_one_wall_top
        && config.min_width_top_surface     == other_config.min_width_top_surface
        && config.seam_slope_type         == other_config.seam_slope_type
        && config.seam_slope_conditional == other_config.seam_slope_conditional
        && config.scarf_angle_threshold  == other_config.scarf_angle_threshold
        && config.scarf_overhang_threshold  == other_config.scarf_overhang_threshold
        && config.scarf_joint_speed       == other_config.scarf_joint_speed
        && config.scarf_joint_flow_ratio       == other_config.scarf_joint_flow_ratio
        && config.seam_slope_start_height == other_config.seam_slope_start_height
        && config.seam_slope_entire_loop  == other_config.seam_slope_entire_loop
        && config.seam_slope_min_length   == other_config.seam_slope_min_length
        && config.seam_slope_steps        == other_config.seam_slope_steps
        && config.seam_slope_inner_walls  == other_config.seam_slope_inner_walls;
}

// Orca: The parts of `slices` over the void wide enough to be bridged. Narrower ones, as the overhang a sloped wall
// leaves on each layer, are printed by the walls.
static ExPolygons bridged_overhangs(const Layer &layer, const ExPolygons &slices, coord_t wall_width)
{
    return layer.lower_layer == nullptr ? ExPolygons() : opening_ex(diff_ex(slices, layer.lower_layer->lslices), float(wall_width));
}

// Orca: Each region of a multi-material object, painted or a part of its own, is printed within its own outline, so a
// bridge segmented into a region of its own ends at its neighbours, where a single-material bridge reaches on over the
// supported area around it. Move a strip of the supported neighbours, as wide as their outer wall, to the bridge to
// anchor on, which the infill and the bridge detection then see. The walls of the neighbours are still generated over
// the strip, which is then left to the bridge, see Layer::make_perimeters().
void Layer::anchor_bridges_in_neighbours()
{
    // On the last layer every anchor would be a top surface.
    if (m_regions.size() < 2 || lower_layer == nullptr || upper_layer == nullptr)
        return;
    for (LayerRegion *bridge : m_regions) {
        const float      width     = float(bridge->flow(frExternalPerimeter).scaled_width());
        const ExPolygons slices    = to_expolygons(bridge->slices.surfaces);
        const ExPolygons overhangs = bridged_overhangs(*this, slices, coord_t(width));
        if (overhangs.empty())
            continue;
        // A top surface of a neighbour would show the bridge's filament. The slivers narrower than a wall the outline of
        // a sloped object leaves uncovered are not surfaces to see.
        const ExPolygons top = opening_ex(diff_ex(lslices, upper_layer->lslices), width / 2);
        // The strip replaces the outer wall of the neighbour, which it keeps along the outline of the object.
        ExPolygons anchors;
        for (const LayerRegion *neighbour : m_regions)
            if (neighbour != bridge && ! neighbour->slices.empty()) {
                const float neighbour_width = float(neighbour->flow(frExternalPerimeter).scaled_width());
                Polygons    reach           = intersection(offset(overhangs, neighbour_width), offset(lslices, -neighbour_width));
                if (! top.empty())
                    reach = diff(reach, top);
                append(anchors, intersection_ex(intersection_ex(neighbour->slices.surfaces, lower_layer->lslices), reach));
            }
        if (anchors.empty())
            continue;
        const Polygons inside = offset(lslices, -width);
        // The gaps narrower than a wall the anchors leave in the bridge, as of a thin line of a neighbour between two
        // bridges or of a crack between two regions, go to the bridge too, or they would be walled.
        const ExPolygons anchored = union_ex(slices, anchors);
        ExPolygons gaps = intersection_ex(diff_ex(closing_ex(anchored, width / 2), anchored), intersection(offset(anchors, width), inside));
        // A gap is kept or left whole: cutting it would leave a crack along the bridge, which would be walled.
        if (! top.empty())
            gaps.erase(std::remove_if(gaps.begin(), gaps.end(), [&top](const ExPolygon &gap) { return ! intersection_ex(gap, top).empty(); }),
                       gaps.end());
        append(anchors, std::move(gaps));
        for (LayerRegion *neighbour : m_regions)
            if (neighbour != bridge && ! neighbour->slices.empty())
                neighbour->slices.set(diff_ex(neighbour->slices.surfaces, anchors), stInternal);
        bridge->slices.set(union_ex(slices, anchors), stInternal);
    }
}

void Layer::export_region_slices_to_svg(const char *path) const
{
    BoundingBox bbox;
    for (const auto *region : m_regions)
        for (const auto &surface : region->slices.surfaces)
            bbox.merge(get_extents(surface.expolygon));
    Point legend_size = export_surface_type_legend_to_svg_box_size();
    Point legend_pos(bbox.min(0), bbox.max(1));
    bbox.merge(Point(std::max(bbox.min(0) + legend_size(0), bbox.max(0)), bbox.max(1) + legend_size(1)));

    SVG svg(path, bbox);
    const float transparency = 0.5f;
    for (const auto *region : m_regions)
        for (const auto &surface : region->slices.surfaces)
            svg.draw(surface.expolygon, surface_type_to_color_name(surface.surface_type), transparency);
    export_surface_type_legend_to_svg(svg, legend_pos);
    svg.Close();
}

// Export to "out/LayerRegion-name-%d.svg" with an increasing index with every export.
void Layer::export_region_slices_to_svg_debug(const char *name) const
{
    static size_t idx = 0;
    this->export_region_slices_to_svg(debug_out_path("Layer-slices-%s-%d.svg", name, idx ++).c_str());
}

void Layer::export_region_fill_surfaces_to_svg(const char *path) const
{
    BoundingBox bbox;
    for (const auto *region : m_regions)
        for (const auto &surface : region->slices.surfaces)
            bbox.merge(get_extents(surface.expolygon));
    Point legend_size = export_surface_type_legend_to_svg_box_size();
    Point legend_pos(bbox.min(0), bbox.max(1));
    bbox.merge(Point(std::max(bbox.min(0) + legend_size(0), bbox.max(0)), bbox.max(1) + legend_size(1)));

    SVG svg(path, bbox);
    const float transparency = 0.5f;
    for (const auto *region : m_regions)
        for (const auto &surface : region->slices.surfaces)
            svg.draw(surface.expolygon, surface_type_to_color_name(surface.surface_type), transparency);
    export_surface_type_legend_to_svg(svg, legend_pos);
    svg.Close();
}

//BBS: method to simplify support path
void Layer::simplify_support_entity_collection(ExtrusionEntityCollection* entity_collection)
{
    for (size_t i = 0; i < entity_collection->entities.size(); i++) {
        if (ExtrusionEntityCollection* collection = dynamic_cast<ExtrusionEntityCollection*>(entity_collection->entities[i]))
            this->simplify_support_entity_collection(collection);
        else if (ExtrusionPath* path = dynamic_cast<ExtrusionPath*>(entity_collection->entities[i]))
            this->simplify_support_path(path);
        else if (ExtrusionMultiPath* multipath = dynamic_cast<ExtrusionMultiPath*>(entity_collection->entities[i]))
            this->simplify_support_multi_path(multipath);
        else if (ExtrusionLoop* loop = dynamic_cast<ExtrusionLoop*>(entity_collection->entities[i]))
            this->simplify_support_loop(loop);
        else
            throw Slic3r::InvalidArgument("Invalid extrusion entity supplied to simplify_support_entity_collection()");
    }
}
//BBS: method to simplify support path
void Layer::simplify_support_path(ExtrusionPath * path)
{
    const auto &print_config = this->object()->print()->config();
    const bool spiral_mode = print_config.spiral_mode;
    const bool enable_arc_fitting = print_config.enable_arc_fitting.value == ArcFittingMode::Enabled;
    const auto scaled_resolution = scaled<double>(print_config.resolution.value);

    if (enable_arc_fitting &&
        !spiral_mode) {
        path->simplify_by_fitting_arc(SCALED_SUPPORT_RESOLUTION);
    } else {
        path->simplify(scaled_resolution);
    }
}
//BBS: method to simplify support path
void Layer::simplify_support_multi_path(ExtrusionMultiPath* multipath)
{
    const auto &print_config = this->object()->print()->config();
    const bool spiral_mode = print_config.spiral_mode;
    const bool enable_arc_fitting = print_config.enable_arc_fitting.value == ArcFittingMode::Enabled;
    const auto scaled_resolution = scaled<double>(print_config.resolution.value);

    for (size_t i = 0; i < multipath->paths.size(); ++i) {
        if (enable_arc_fitting &&
            !spiral_mode) {
            multipath->paths[i].simplify_by_fitting_arc(SCALED_SUPPORT_RESOLUTION);
        } else {
            multipath->paths[i].simplify(scaled_resolution);
        }
    }
}
//BBS: method to simplify support path
void Layer::simplify_support_loop(ExtrusionLoop* loop)
{
    const auto &print_config = this->object()->print()->config();
    const bool spiral_mode = print_config.spiral_mode;
    const bool enable_arc_fitting = print_config.enable_arc_fitting.value == ArcFittingMode::Enabled;
    const auto scaled_resolution = scaled<double>(print_config.resolution.value);

    for (size_t i = 0; i < loop->paths.size(); ++i) {
        if (enable_arc_fitting &&
            !spiral_mode) {
            loop->paths[i].simplify_by_fitting_arc(SCALED_SUPPORT_RESOLUTION);
        } else {
            loop->paths[i].simplify(scaled_resolution);
        }
    }
}

// Export to "out/LayerRegion-name-%d.svg" with an increasing index with every export.
void Layer::export_region_fill_surfaces_to_svg_debug(const char *name) const
{
    static size_t idx = 0;
    this->export_region_fill_surfaces_to_svg(debug_out_path("Layer-fill_surfaces-%s-%d.svg", name, idx ++).c_str());
}

coordf_t Layer::get_sparse_infill_max_void_area()
{
    double max_void_area = 0.;
    for (auto layerm : m_regions) {
        Flow flow = layerm->flow(frInfill);
        const PrintRegionConfig &config = layerm->region().config();
        float density = config.sparse_infill_density;
        InfillPattern pattern = config.sparse_infill_pattern;
        if (density == 0.)
            return -1;
        // Orca: the adaptive TPMS infill is as sparse as its interior density.
        if (density < 100.f && config.adaptive_infill_mode != AdaptiveInfillMode::Disabled && is_adaptive_infill_pattern(pattern))
            density = std::min(density, std::max(1.f, float(config.adaptive_infill_interior_density)));

        //BBS: rough estimation and need to be optimized
        double spacing = flow.scaled_spacing() * (100 - density) / density;
        switch (pattern) {
            case ipConcentric:
            case ipSpiralInset:
            case ipRectilinear:
            case ipLine:
            case ipGyroid:
            case ipTpmsD:
            case ipTpmsFK:
            case ipAlignedRectilinear:
            case ipOctagramSpiral:
            case ipHilbertCurve:
            case ipLateralHoneycomb:
            case ip3DHoneycomb:
            case ipArchimedeanChords:
                max_void_area = std::max(max_void_area, spacing * spacing);
                break;
            case ipGrid:
            case ipLateralLattice:
            case ipHoneycomb:
            case ipLightning:
                max_void_area = std::max(max_void_area, 4.0 * spacing * spacing);
                break;
            case ipCubic:
            case ipAdaptiveCubic:
            case ipTriangles:
            case ipStars:
            case ipSupportCubic:
                max_void_area = std::max(max_void_area, 4.5 * spacing * spacing);
                break;
            default:
                max_void_area = std::max(max_void_area, spacing * spacing);
                break;
        }
    };
    return max_void_area;
}

size_t Layer::get_extruder_id(unsigned int filament_id) const
{
    return m_object->print()->get_extruder_id(filament_id);
}

BoundingBox get_extents(const LayerRegion &layer_region)
{
    BoundingBox bbox;
    if (!layer_region.slices.surfaces.empty()) {
        bbox = get_extents(layer_region.slices.surfaces.front());
        for (auto it = layer_region.slices.surfaces.cbegin() + 1; it != layer_region.slices.surfaces.cend(); ++it)
            bbox.merge(get_extents(*it));
    }
    return bbox;
}

BoundingBox get_extents(const LayerRegionPtrs &layer_regions)
{
    BoundingBox bbox;
    if (!layer_regions.empty()) {
        bbox = get_extents(*layer_regions.front());
        for (auto it = layer_regions.begin() + 1; it != layer_regions.end(); ++it)
            bbox.merge(get_extents(**it));
    }
    return bbox;
}

}

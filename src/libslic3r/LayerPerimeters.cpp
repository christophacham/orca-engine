#include "Layer.hpp"
#include "ClipperUtils.hpp"
#include "ExPolygon.hpp"
#include "ExtrusionEntity.hpp"
#include "ExtrusionEntityCollection.hpp"
#include "Flow.hpp"
#include "PerimeterGenerator.hpp"
#include "Point.hpp"
#include "Polygon.hpp"
#include "Polyline.hpp"
#include "Print.hpp"
#include "PrintConfig.hpp"
#include "Surface.hpp"
#include "SurfaceCollection.hpp"
#include "libslic3r.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <utility>
#include <vector>

#include <boost/log/trivial.hpp>

namespace Slic3r {

void LayerRegion::make_perimeters(const SurfaceCollection &slices, const LayerRegionPtrs &compatible_regions, SurfaceCollection* fill_surfaces, ExPolygons* fill_no_overlap)
{
    this->perimeters.clear();
    this->thin_fills.clear();

    const PrintConfig       &print_config  = this->layer()->object()->print()->config();
    const PrintRegionConfig &region_config = this->region().config();
    const PrintObjectConfig& object_config = this->layer()->object()->config();
    // This needs to be in sync with PrintObject::_slice() slicing_mode_normal_below_layer!
    bool spiral_mode = this->is_spiral_vase_active();

    double model_rotation_rad = 0.0;
    if (region_config.align_infill_direction_to_model) {
        auto m = this->layer()->object()->trafo().matrix();
        model_rotation_rad = std::atan2((double)m(1, 0), (double)m(0, 0));
    }
    PerimeterGenerator g(
        // input:
        &slices,
        &compatible_regions,
        this->layer()->height,
        this->layer()->slice_z,
        this->flow(frPerimeter),
        &region_config,
        &this->layer()->object()->config(),
        &print_config,
        spiral_mode,
        model_rotation_rad,
        
        // output:
        &this->perimeters,
        &this->thin_fills,
        fill_surfaces,
        //BBS
        fill_no_overlap
    );
    
    if (this->layer()->upper_layer != NULL)
        g.upper_slices = &this->layer()->upper_layer->lslices;

    int region_id = this->region().print_object_region_id();
    if (this->layer()->upper_layer != NULL)
        g.upper_slices_same_region = &this->layer()->upper_layer->get_region(region_id)->slices;

    g.layer_id              = (int)this->layer()->id();
    g.ext_perimeter_flow    = this->flow(frExternalPerimeter);
    g.overhang_flow         = this->bridging_flow(frPerimeter, object_config.thick_bridges);
    g.solid_infill_flow     = this->flow(frSolidInfill);

    // Cumulative sum of polygons over all the regions, less what the lower layer could not print.
    ExPolygons lower_slices;
    if (this->layer()->lower_layer != nullptr) {
        lower_slices   = g.printable_slices(this->layer()->lower_layer->lslices);
        g.lower_slices = &lower_slices;
    }

    if (this->layer()->object()->config().wall_generator.value == PerimeterGeneratorType::Arachne && !spiral_mode)
        g.process_arachne();
    else
        g.process_classic();
}

// Orca: The parts of `slices` over the void wide enough to be bridged. Narrower ones, as the overhang a sloped wall
// leaves on each layer, are printed by the walls.
static ExPolygons bridged_overhangs(const Layer &layer, const ExPolygons &slices, coord_t wall_width)
{
    return layer.lower_layer == nullptr ? ExPolygons() : opening_ex(diff_ex(slices, layer.lower_layer->lslices), float(wall_width));
}

// Orca: The parts of the other regions of `layer` within reach of the walls of `layerms` along their overhangs. A bridge
// segmented into a region of its own would be walled in mid air along its neighbours, where a single-material bridge
// has no walls. Generating its walls over these parts too and removing what lands on them leaves the walls to the
// outline of the object, as on a single-material bridge.
static ExPolygons neighbours_along_overhangs(const Layer &layer, const LayerRegionPtrs &layerms)
{
    const LayerRegion &layerm     = *layerms.front();
    const int          wall_loops = layerm.region().config().wall_loops.value;
    if (layer.lower_layer == nullptr || wall_loops <= 0)
        return {};
    ExPolygons own;
    ExPolygons others;
    for (const LayerRegion *region : layer.regions())
        append(std::find(layerms.begin(), layerms.end(), region) == layerms.end() ? others : own, to_expolygons(region->slices.surfaces));
    const coord_t    wall_width = layerm.flow(frExternalPerimeter).scaled_width();
    const ExPolygons overhangs  = others.empty() ? ExPolygons() : bridged_overhangs(layer, own, wall_width);
    if (overhangs.empty())
        return {};
    // Far enough for the walls along the far side of these parts to stay off the anchor of the bridge, and for the
    // extra perimeters on overhangs to find the bridge anchored there, as on a single-material object.
    const float walls = float(wall_width + wall_loops * layerm.flow(frPerimeter).scaled_spacing());
    ExPolygons  out   = intersection_ex(others, offset(overhangs, walls + float(wall_width + scale_(EXTERNAL_INFILL_MARGIN))));
    // Only the neighbours the overhangs hang from, past the strip they may have handed over to anchor on.
    const Polygons along = offset(overhangs, float(2 * wall_width));
    out.erase(std::remove_if(out.begin(), out.end(), [&along](const ExPolygon &expoly) { return intersection(along, expoly).empty(); }), out.end());
    // Along the outline of the object, the neighbours may be thinner than the walls. Add the void past their outline,
    // so that the walls along it are removed too. The void past the outline of these regions keeps their walls.
    if (! out.empty())
        append(out, diff_ex(offset(out, walls), union_(to_polygons(layer.lslices), offset(own, float(wall_width / 2)))));
    return out;
}

// Orca: The runs of `polyline` outside `area`, in the order and the direction it is extruded in. Clipping a polyline
// crossing the boundary of `area` does not keep those, so it is clipped segment by segment.
static Polylines runs_outside(const Polyline &polyline, const Polygons &area)
{
    if (const Polylines whole = diff_pl(polyline, area); whole.empty() || std::abs(total_length(whole) - polyline.length()) < SCALED_EPSILON)
        return whole.empty() ? Polylines() : Polylines{ polyline };
    Polylines runs;
    for (size_t i = 1; i < polyline.size(); ++ i) {
        const Point &a      = polyline.points[i - 1];
        const Point &b      = polyline.points[i];
        const Vec2d  dir    = (b - a).cast<double>();
        Polylines    pieces = diff_pl(Polyline{ a, b }, area);
        for (Polyline &piece : pieces)
            if (dir.dot((piece.last_point() - piece.first_point()).cast<double>()) < 0.)
                piece.reverse();
        std::sort(pieces.begin(), pieces.end(), [&a, &dir](const Polyline &l, const Polyline &r) {
            return dir.dot((l.first_point() - a).cast<double>()) < dir.dot((r.first_point() - a).cast<double>());
        });
        for (Polyline &piece : pieces) {
            if (! runs.empty() && runs.back().last_point() == piece.first_point())
                runs.back().append(piece.last_point());
            else
                runs.emplace_back(std::move(piece));
        }
    }
    return runs;
}

// Orca: Removes the parts of the extrusions over `area`. One crossing its boundary is split into the runs left outside.
static void remove_extrusions_over(ExtrusionEntityCollection &collection, const Polygons &area)
{
    ExtrusionEntitiesPtr kept;
    for (ExtrusionEntity *entity : collection.entities) {
        if (auto *child = dynamic_cast<ExtrusionEntityCollection*>(entity)) {
            remove_extrusions_over(*child, area);
            if (child->empty())
                delete child;
            else
                kept.emplace_back(child);
            continue;
        }
        ExtrusionPaths paths;
        if (auto *loop = dynamic_cast<ExtrusionLoop*>(entity))
            paths = loop->paths;
        else if (auto *multi_path = dynamic_cast<ExtrusionMultiPath*>(entity))
            paths = multi_path->paths;
        else if (auto *path = dynamic_cast<ExtrusionPath*>(entity))
            paths.emplace_back(*path);
        std::vector<ExtrusionPaths> runs;
        double                      length = 0.;
        for (const ExtrusionPath &path : paths)
            for (Polyline &run : runs_outside(path.polyline.to_polyline(), area)) {
                length += run.length();
                if (runs.empty() || runs.back().back().last_point() != run.first_point())
                    runs.emplace_back();
                runs.back().emplace_back(Polyline3(run), path);
            }
        if (paths.empty() || std::abs(length - entity->length()) < SCALED_EPSILON) {
            kept.emplace_back(entity);
            continue;
        }
        // A loop cut away from its start runs on from its last run into its first one.
        if (entity->is_loop() && runs.size() > 1 && runs.back().back().last_point() == runs.front().front().first_point()) {
            append(runs.back(), std::move(runs.front()));
            runs.front() = std::move(runs.back());
            runs.pop_back();
        }
        for (ExtrusionPaths &run : runs) {
            const double run_length = std::accumulate(run.begin(), run.end(), 0., [](double l, const ExtrusionPath &p) { return l + p.length(); });
            // A stub no longer than it is wide would only leave a blob.
            if (run_length <= scale_(run.front().width))
                continue;
            ExtrusionEntity *clipped;
            if (run.size() == 1) {
                clipped = new ExtrusionPath(std::move(run.front()));
            } else {
                auto *multi_path  = new ExtrusionMultiPath();
                multi_path->paths = std::move(run);
                clipped           = multi_path;
            }
            clipped->inset_idx = entity->inset_idx;
            kept.emplace_back(clipped);
        }
        delete entity;
    }
    collection.entities = std::move(kept);
}

// Here the perimeters are created cummulatively for all layer regions sharing the same parameters influencing the perimeters.
// The perimeter paths and the thin fills (ExtrusionEntityCollection) are assigned to the first compatible layer region.
// The resulting fill surface is split back among the originating regions.
void Layer::make_perimeters()
{
    BOOST_LOG_TRIVIAL(trace) << "Generating perimeters for layer " << this->id();

    const auto clear_generated_extrusions = [](LayerRegion *layer_region) {
        layer_region->perimeters.clear();
        layer_region->fills.clear();
        layer_region->thin_fills.clear();
    };

    // keep track of regions whose perimeters we have already generated
    std::vector<unsigned char> done(m_regions.size(), false);

    for (LayerRegionPtrs::iterator layerm = m_regions.begin(); layerm != m_regions.end(); ++ layerm)
    	if ((*layerm)->slices.empty()) {
 			(*layerm)->perimeters.clear();
 			(*layerm)->fills.clear();
 			(*layerm)->thin_fills.clear();
    	} else {
	        size_t region_id = layerm - m_regions.begin();
	        if (done[region_id])
	            continue;
	        BOOST_LOG_TRIVIAL(trace) << "Generating perimeters for layer " << this->id() << ", region " << region_id;
	        done[region_id] = true;
	        const PrintRegion &this_region = (*layerm)->region();

	        // find compatible regions
	        LayerRegionPtrs layerms;
	        layerms.push_back(*layerm);
	        for (LayerRegionPtrs::const_iterator it = layerm + 1; it != m_regions.end(); ++it)
	            if (! (*it)->slices.empty()) {
		            LayerRegion* other_layerm = *it;
		            const PrintRegion &other_region = other_layerm->region();
                    // Per-part gradient tags a region with its owning ModelVolume; merging two
                    // differently-tagged regions would collapse volumes that need independent
                    // gradient runs. Both tags are invalid unless per-part gradient is on, so
                    // this is a no-op for every other configuration.
                    if (this_region.gradient_volume_id() != other_region.gradient_volume_id())
                        continue;
                    if (is_perimeter_compatible(*m_object->print(), this_region, other_region))
                    {
                        clear_generated_extrusions(other_layerm);
                        layerms.push_back(other_layerm);
                        done[it - m_regions.begin()] = true;
                    }
		        }

	        // Orca: The walls of these regions are generated over the neighbours along their bridges and over the strips they
	        // handed to bridges of other regions to anchor on, then removed from there.
	        ExPolygons clipped = neighbours_along_overhangs(*this, layerms);
	        Polygons   group_slices;
	        for (const LayerRegion *l : layerms)
	            polygons_append(group_slices, to_polygons(l->slices.surfaces));
	        for (const LayerRegion *l : layerms)
	            if (const ExPolygons slices = to_expolygons(l->slices.surfaces); slices != l->raw_slices)
	                // A strip handed to a region of this group keeps the walls they share.
	                append(clipped, diff_ex(l->raw_slices, group_slices));
	        clipped = union_ex(clipped);
	        if (layerms.size() == 1 && clipped.empty()) {  // optimization
	            // The perimeter generator appends to these, so perimeters made again (other walls) start from none, as a first
	            // slice does.
	            (*layerm)->fill_surfaces.surfaces.clear();
	            (*layerm)->fill_no_overlap_expolygons.clear();
                (*layerm)->make_perimeters((*layerm)->slices, {*layerm}, &(*layerm)->fill_surfaces, &(*layerm)->fill_no_overlap_expolygons);
	            (*layerm)->fill_expolygons = to_expolygons((*layerm)->fill_surfaces.surfaces);
	        } else {
	            // Orca: Unlike the compatible regions above, the initiating region has not
	            // been cleared yet and may contain paths from a previous incompatible run.
	            clear_generated_extrusions(*layerm);

	            SurfaceCollection new_slices;
	            // Use the region with highest infill rate, as the make_perimeters() function below decides on the gap fill based on the infill existence.
	            LayerRegion *layerm_config = layerms.front();
	            {
	                // group slices (surfaces) according to number of extra perimeters
	                std::map<unsigned short, Surfaces> slices;  // extra_perimeters => [ surface, surface... ]
	                for (LayerRegion *layerm : layerms) {
	                    for (const Surface &surface : layerm->slices.surfaces)
	                        slices[surface.extra_perimeters].emplace_back(surface);
	                    if (layerm->region().config().sparse_infill_density > layerm_config->region().config().sparse_infill_density)
	                    	layerm_config = layerm;
	                }
	                for (const ExPolygon &expoly : clipped)
	                    slices.begin()->second.emplace_back(slices.begin()->second.front(), expoly);
	                // merge the surfaces assigned to each group
	                for (std::pair<const unsigned short,Surfaces> &surfaces_with_extra_perimeters : slices)
	                    new_slices.append(offset_ex(surfaces_with_extra_perimeters.second, ClipperSafetyOffset), surfaces_with_extra_perimeters.second.front());
	            }

	            // make perimeters
	            SurfaceCollection fill_surfaces;
                //BBS
                ExPolygons fill_no_overlap;
	            layerm_config->make_perimeters(new_slices, layerms, &fill_surfaces, &fill_no_overlap);
	            if (! clipped.empty()) {
	                // The fill there is dropped below, with the fill outside the slices of these regions.
	                remove_extrusions_over(layerm_config->perimeters, to_polygons(clipped));
	                remove_extrusions_over(layerm_config->thin_fills, to_polygons(clipped));
	            }

	            // assign fill_surfaces to each layer, clearing those of a previous run first, which an empty fill would keep
	            for (LayerRegion *l : layerms) {
	                l->fill_expolygons.clear();
	                l->fill_surfaces.clear();
	                l->fill_no_overlap_expolygons.clear();
	            }
	            if (!fill_surfaces.surfaces.empty()) {
	                for (LayerRegionPtrs::iterator l = layerms.begin(); l != layerms.end(); ++l) {
	                    // Separate the fill surfaces.
	                    ExPolygons expp = intersection_ex(fill_surfaces.surfaces, (*l)->slices.surfaces);
	                    (*l)->fill_expolygons = expp;
	                    (*l)->fill_surfaces.set(std::move(expp), fill_surfaces.surfaces.front());
                        //BBS: Separate fill_no_overlap
                        (*l)->fill_no_overlap_expolygons = intersection_ex((*l)->slices.surfaces, fill_no_overlap);
	                }

	                // When counterbore hole bridging (chbFilled) is active, process_no_bridge may
	                // create fill surfaces that extend beyond all region slices (e.g. by clearing
	                // holes in the bridge expolygon). These "extra" fills are lost during the
	                // intersection-based splitting above. Recover them and assign to the first
	                // merged region so the sacrificial bridge layer is not broken.
	                if (layerm_config->region().config().counterbore_hole_bridging.value != chbNone) {
	                    Polygons all_region_slices_p;
	                    for (LayerRegion *l : layerms)
	                        polygons_append(all_region_slices_p, to_polygons(l->slices.surfaces));
	                    polygons_append(all_region_slices_p, to_polygons(clipped));
	                    ExPolygons extra_fill = diff_ex(fill_surfaces.surfaces, all_region_slices_p, ApplySafetyOffset::Yes);
	                    if (!extra_fill.empty()) {
	                        append(layerms.front()->fill_expolygons, extra_fill);
	                        layerms.front()->fill_expolygons = union_ex(layerms.front()->fill_expolygons);
	                        layerms.front()->fill_surfaces.append(std::move(extra_fill), fill_surfaces.surfaces.front());
	                    }
	                }
	            }
	        }
	    }
    BOOST_LOG_TRIVIAL(trace) << "Generating perimeters for layer " << this->id() << " - Done";
}

} // namespace Slic3r

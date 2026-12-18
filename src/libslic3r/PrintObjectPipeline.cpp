#include "ExPolygon.hpp"
#include "Config.hpp"
#include "Exception.hpp"
#include "Line.hpp"
#include "Flow.hpp"
#include "Model.hpp"
#include "Point.hpp"
#include "Polygon.hpp"
#include "Polyline.hpp"
#include "Print.hpp"
#include "BeltTransform.hpp"

#include "BoundingBox.hpp"
#include "ClipperUtils.hpp"
#include "ConnectedBodies.hpp"
#include "Geometry.hpp"
#include "I18N.hpp"
#include "Layer.hpp"
#include "MutablePolygon.hpp"
#include "PerimeterGenerator.hpp"
#include "PrintBase.hpp"
#include "PrintConfig.hpp"
#include "IndexedMesh.hpp"
#include "Support/SupportMaterial.hpp"
#include "Support/SupportCommon.hpp"
#include "Support/SupportSpotsGenerator.hpp"
#include "Support/TreeSupport.hpp"
#include "Surface.hpp"
#include "Slicing.hpp"
#include "Tesselate.hpp"
#include "TriangleMeshSlicer.hpp"
#include "Utils.hpp"
#include "Fill/FillAdaptive.hpp"
#include "Fill/Fill.hpp"
#include "Fill/FillLightning.hpp"
#include "Fill/AdaptiveInfillField.hpp"
#include "format.hpp"
#include "AABBTreeIndirect.hpp"
#include "AABBTreeLines.hpp"
#include "libslic3r.h"

#include <algorithm>
#include <cmath>
#include <chrono>
#include <Shiny/ShinyMacros.h>
#include <boost/date_time/posix_time/ptime.hpp>
#include <boost/date_time/posix_time/posix_time_types.hpp>
#include <array>
#include <cstddef>
#include <cstdlib>
#include <cstdint>
#include <float.h>
#include <array>
#include <functional>
#include <ios>
#include <iomanip>
#include <initializer_list>
#include <iterator>
#include <memory>
#include <limits>
#include <map>
#include <math.h>
#include <mutex>
#include <set>
#include <optional>
#include <ratio>
#include <string>
#include <oneapi/tbb/blocked_range.h>
#include <oneapi/tbb/concurrent_vector.h>
#include <oneapi/tbb/parallel_for.h>
#include <string_view>
#include <tuple>
#include <unordered_set>
#include <utility>

#include <boost/log/trivial.hpp>
#include <Eigen/Core>

#include <tbb/parallel_for.h>
#include <tbb/parallel_invoke.h>
#include <tbb/spin_mutex.h>
#include <tbb/concurrent_unordered_set.h>

#include <Shiny/Shiny.h>
#include <vector>
#include <tbb/concurrent_unordered_map.h>
#include "ExtrusionEntityCollection.hpp"
#include "Fill/FillBase.hpp"
#include "Fill/Lightning/Generator.hpp"
#include "SurfaceCollection.hpp"
#include "TriangleMesh.hpp"
#include "BeltBrim.hpp"

namespace Slic3r { enum class EnforcerBlockerType : int8_t; }

using namespace std::literals;

//! macro used to mark string used at localization,
//! return same string
#define L(s) Slic3r::I18N::translate(s)

// #define PRINT_OBJECT_TIMING

#ifdef PRINT_OBJECT_TIMING
    // time limit for one Clipper operation (union / diff / offset), in ms
    #define PRINT_OBJECT_TIME_LIMIT_DEFAULT 50
    #include <boost/current_function.hpp>
    #include "Timer.hpp"
    #define PRINT_OBJECT_TIME_LIMIT_SECONDS(limit) Timing::TimeLimitAlarm time_limit_alarm(uint64_t(limit) * 1000000000l, BOOST_CURRENT_FUNCTION)
    #define PRINT_OBJECT_TIME_LIMIT_MILLIS(limit) Timing::TimeLimitAlarm time_limit_alarm(uint64_t(limit) * 1000000l, BOOST_CURRENT_FUNCTION)
#else
    #define PRINT_OBJECT_TIME_LIMIT_SECONDS(limit) do {} while(false)
    #define PRINT_OBJECT_TIME_LIMIT_MILLIS(limit) do {} while(false)
#endif // PRINT_OBJECT_TIMING

#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
#define SLIC3R_DEBUG
#endif

// #define SLIC3R_DEBUG
// Make assert active if SLIC3R_DEBUG
#ifdef SLIC3R_DEBUG
    #undef NDEBUG
    #define DEBUG
    #define _DEBUG
    #include "SVG.hpp"
    #undef assert
    #include <cassert>
#endif

namespace Slic3r {

// Orca: See Layer::anchor_bridges_in_neighbours(). Applied to the untyped slices restored from the raw slices, so that
// the anchors follow the current wall widths. A layer only reads the lslices of the layers next to it, which this does
// not change.
template<typename ThrowOnCancel>
static void anchor_bridges_in_neighbours(const LayerPtrs &layers, ThrowOnCancel throw_on_cancel)
{
    tbb::parallel_for(tbb::blocked_range<size_t>(0, layers.size()),
        [&layers, &throw_on_cancel](const tbb::blocked_range<size_t> &range) {
            for (size_t layer_idx = range.begin(); layer_idx < range.end(); ++ layer_idx) {
                throw_on_cancel();
                layers[layer_idx]->anchor_bridges_in_neighbours();
            }
        });
    throw_on_cancel();
}

// 1) Merges typed region slices into stInternal type.
// 2) Increases an "extra perimeters" counter at region slices where needed.
// 3) Generates perimeters, gap fills and fill regions (fill regions of type stInternal).
void PrintObject::make_perimeters()
{
    // prerequisites
    this->slice();

    if (! this->set_started(posPerimeters))
        return;

    m_print->set_status(15, L("Generating walls"));
    BOOST_LOG_TRIVIAL(info) << "Generating walls..." << log_memory_info();

    // Revert the typed slices into untyped slices, together with the anchors handed to bridges by a previous run.
    for (Layer *layer : m_layers) {
        layer->restore_untyped_slices();
        m_print->throw_if_canceled();
    }
    m_typed_slices = false;
    anchor_bridges_in_neighbours(m_layers, [this]() { m_print->throw_if_canceled(); });

    // compare each layer to the one below, and mark those slices needing
    // one additional inner perimeter, like the top of domed objects-

    // this algorithm makes sure that at least one perimeter is overlapping
    // but we don't generate any extra perimeter if fill density is zero, as they would be floating
    // inside the object - infill_only_where_needed should be the method of choice for printing
    // hollow objects
    for (size_t region_id = 0; region_id < this->num_printing_regions(); ++ region_id) {
        const PrintRegion &region = this->printing_region(region_id);
        //BBS: remove extra_perimeters, always false
        //if (! region.config().extra_perimeters || region.config().wall_loops == 0 || region.config().sparse_infill_density == 0 || this->layer_count() < 2)
            continue;

        BOOST_LOG_TRIVIAL(debug) << "Generating extra perimeters for region " << region_id << " in parallel - start";
        tbb::parallel_for(
            tbb::blocked_range<size_t>(0, m_layers.size() - 1),
            [this, &region, region_id](const tbb::blocked_range<size_t>& range) {
                for (size_t layer_idx = range.begin(); layer_idx < range.end(); ++ layer_idx) {
                    m_print->throw_if_canceled();
                    LayerRegion &layerm                     = *m_layers[layer_idx]->get_region(region_id);
                    const LayerRegion &upper_layerm         = *m_layers[layer_idx+1]->get_region(region_id);
                    const Polygons upper_layerm_polygons    = to_polygons(upper_layerm.slices.surfaces);
                    // Filter upper layer polygons in intersection_ppl by their bounding boxes?
                    // my $upper_layerm_poly_bboxes= [ map $_->bounding_box, @{$upper_layerm_polygons} ];
                    const double total_loop_length      = total_length(upper_layerm_polygons);
                    const coord_t perimeter_spacing     = layerm.flow(frPerimeter).scaled_spacing();
                    const Flow ext_perimeter_flow       = layerm.flow(frExternalPerimeter);
                    const coord_t ext_perimeter_width   = ext_perimeter_flow.scaled_width();
                    const coord_t ext_perimeter_spacing = ext_perimeter_flow.scaled_spacing();

                    for (Surface &slice : layerm.slices.surfaces) {
                        for (;;) {
                            // compute the total thickness of perimeters
                            const coord_t perimeters_thickness = ext_perimeter_width/2 + ext_perimeter_spacing/2
                                + (region.config().wall_loops-1 + slice.extra_perimeters) * perimeter_spacing;
                            // define a critical area where we don't want the upper slice to fall into
                            // (it should either lay over our perimeters or outside this area)
                            const coord_t critical_area_depth = coord_t(perimeter_spacing * 1.5);
                            const Polygons critical_area = diff(
                                offset(slice.expolygon, float(- perimeters_thickness)),
                                offset(slice.expolygon, float(- perimeters_thickness - critical_area_depth))
                            );
                            // check whether a portion of the upper slices falls inside the critical area
                            const Polylines intersection = intersection_pl(to_polylines(upper_layerm_polygons), critical_area);
                            // only add an additional loop if at least 30% of the slice loop would benefit from it
                            if (total_length(intersection) <=  total_loop_length*0.3)
                                break;
                            /*
                            if (0) {
                                require "Slic3r/SVG.pm";
                                Slic3r::SVG::output(
                                    "extra.svg",
                                    no_arrows   => 1,
                                    expolygons  => union_ex($critical_area),
                                    polylines   => [ map $_->split_at_first_point, map $_->p, @{$upper_layerm->slices} ],
                                );
                            }
                            */
                            ++ slice.extra_perimeters;
                        }
                        #ifdef DEBUG
                            if (slice.extra_perimeters > 0)
                                printf("  adding %d more perimeter(s) at layer %zu\n", slice.extra_perimeters, layer_idx);
                        #endif
                    }
                }
            });
        m_print->throw_if_canceled();
        BOOST_LOG_TRIVIAL(debug) << "Generating extra perimeters for region " << region_id << " in parallel - end";
    }

    BOOST_LOG_TRIVIAL(debug) << "Generating perimeters in parallel - start";
    tbb::parallel_for(
        tbb::blocked_range<size_t>(0, m_layers.size()),
        [this](const tbb::blocked_range<size_t>& range) {
            for (size_t layer_idx = range.begin(); layer_idx < range.end(); ++ layer_idx) {
                m_print->throw_if_canceled();
                m_layers[layer_idx]->make_perimeters();
            }
        }
    );
    m_print->throw_if_canceled();
    BOOST_LOG_TRIVIAL(debug) << "Generating perimeters in parallel - end";

    this->set_done(posPerimeters);
}

void PrintObject::prepare_infill()
{
    if (! this->set_started(posPrepareInfill))
        return;
    m_print->set_status(25, L("Generating infill regions"));
    if (m_typed_slices) {
        // To improve robustness of detect_surfaces_type() when reslicing (working with typed slices), see GH issue #7442.
        // The preceding step (perimeter generator) only modifies extra_perimeters and the extra perimeters are only used by discover_vertical_shells()
        // with more than a single region. If this step does not use Surface::extra_perimeters or Surface::extra_perimeters is always zero, it is safe
        // to reset to the untyped slices before re-runnning detect_surfaces_type().
        for (Layer* layer : m_layers) {
            layer->restore_untyped_slices_no_extra_perimeters();
            m_print->throw_if_canceled();
        }
        // The walls and the fill regions were generated with the anchors.
        anchor_bridges_in_neighbours(m_layers, [this]() { m_print->throw_if_canceled(); });
    }

    // This will assign a type (top/bottom/internal) to $layerm->slices.
    // Then the classifcation of $layerm->slices is transfered onto
    // the $layerm->fill_surfaces by clipping $layerm->fill_surfaces
    // by the cummulative area of the previous $layerm->fill_surfaces.
    this->detect_surfaces_type();
    m_print->throw_if_canceled();

    // Decide what surfaces are to be filled.
    // Here the stTop / stBottomBridge / stBottom infill is turned to just stInternal if zero top / bottom infill layers are configured.
    // Also tiny stInternal surfaces are turned to stInternalSolid.
    BOOST_LOG_TRIVIAL(info) << "Preparing fill surfaces..." << log_memory_info();
    for (auto *layer : m_layers)
        for (auto *region : layer->m_regions) {
            region->prepare_fill_surfaces();
            m_print->throw_if_canceled();
        }


    // Add solid fills to ensure the shell vertical thickness.
    this->discover_vertical_shells();
    m_print->throw_if_canceled();

    // Debugging output.
#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
    for (size_t region_id = 0; region_id < this->num_printing_regions(); ++ region_id) {
        for (const Layer *layer : m_layers) {
            LayerRegion *layerm = layer->m_regions[region_id];
            layerm->export_region_slices_to_svg_debug("3_discover_vertical_shells-final");
            layerm->export_region_fill_surfaces_to_svg_debug("3_discover_vertical_shells-final");
        } // for each layer
    } // for each region
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */


    // Detect, which fill surfaces are near external layers.
    // They will be split in internal and internal-solid surfaces.
    // The purpose is to add a configurable number of solid layers to support the TOP surfaces
    // and to add a configurable number of solid layers above the BOTTOM / BOTTOMBRIDGE surfaces
    // to close these surfaces reliably.
    //FIXME Vojtech: Is this a good place to add supporting infills below sloping perimeters?
    // Orca: Brought this function call before the process_external_surfaces, to allow bridges over holes to expand more than
    // one perimeter. Example of this is the bridge over the benchy lettering.
    this->discover_horizontal_shells();
    m_print->throw_if_canceled();

#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
    for (size_t region_id = 0; region_id < this->num_printing_regions(); ++ region_id) {
        for (const Layer *layer : m_layers) {
            LayerRegion *layerm = layer->m_regions[region_id];
            layerm->export_region_slices_to_svg_debug("5_discover_horizontal_shells-final");
            layerm->export_region_fill_surfaces_to_svg_debug("5_discover_horizontal_shells-final");
        } // for each layer
    } // for each region
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */

    // this will detect bridges and reverse bridges
    // and rearrange top/bottom/internal surfaces
    // It produces enlarged overlapping bridging areas.
    //
    // 1) stBottomBridge / stBottom infill is grown by 3mm and clipped by the total infill area. Bridges are detected. The areas may overlap.
    // 2) stTop is grown by 3mm and clipped by the grown bottom areas. The areas may overlap.
    // 3) Clip the internal surfaces by the grown top/bottom surfaces.
    // 4) Merge surfaces with the same style. This will mostly get rid of the overlaps.
    //FIXME This does not likely merge surfaces, which are supported by a material with different colors, but same properties.
    this->process_external_surfaces();
    m_print->throw_if_canceled();

    // Debugging output.
#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
    for (size_t region_id = 0; region_id < this->num_printing_regions(); ++ region_id) {
        for (const Layer *layer : m_layers) {
            LayerRegion *layerm = layer->m_regions[region_id];
            layerm->export_region_slices_to_svg_debug("7_process_external_surfaces-final");
            layerm->export_region_fill_surfaces_to_svg_debug("7_process_external_surfaces-final");
        } // for each layer
    } // for each region
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */

    // Only active if config->infill_only_where_needed. This step trims the sparse infill,
    // so it acts as an internal support. It maintains all other infill types intact.
    // Here the internal surfaces and perimeters have to be supported by the sparse infill.
    //FIXME The surfaces are supported by a sparse infill, but the sparse infill is only as large as the area to support.
    // Likely the sparse infill will not be anchored correctly, so it will not work as intended.
    // Also one wishes the perimeters to be supported by a full infill.
    this->clip_fill_surfaces();
    m_print->throw_if_canceled();

#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
    for (size_t region_id = 0; region_id < this->num_printing_regions(); ++ region_id) {
        for (const Layer *layer : m_layers) {
            LayerRegion *layerm = layer->m_regions[region_id];
            layerm->export_region_slices_to_svg_debug("8_clip_surfaces-final");
            layerm->export_region_fill_surfaces_to_svg_debug("8_clip_surfaces-final");
        } // for each layer
    } // for each region
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */

    // Orca: precompute the object's 3D connected bodies for separated infills / per-model
    // centering. Two islands belong to the same body when their slices overlap on adjacent
    // layers; islands that only overlap in top-down projection but never touch (e.g. interleaved
    // chain links) stay separate, matching "split to objects". Each layer island then records
    // the full bounding box of its body, so its infill is centered on that body as if it were
    // sliced alone. Compute this before bridges so anchors and extrusion share the same origin.
    bool needs_separated_components = false;
    for (size_t i = 0; i < this->num_printing_regions(); ++ i) {
        const PrintRegionConfig &rc = this->printing_region(i).config();
        if (rc.separated_infills || rc.center_of_surface_pattern == CenterOfSurfacePattern::Each_Model ||
            (rc.sparse_infill_density > 0 && is_octree_infill_pattern(rc.sparse_infill_pattern))) {
            needs_separated_components = true;
            break;
        }
    }
    // Orca: Fast path: the feature only changes anything when the object is made of more than one
    // connected body. Detect that cheaply the same way as "Split to objects" — more than one
    // model part, or a single part whose mesh is splittable (is_splittable() is cached). A single
    // body already shares the object center, i.e. the default, so skip the connectivity pass.
    if (needs_separated_components) {
        int                parts      = 0;
        const ModelVolume *first_part = nullptr;
        for (const ModelVolume *v : this->model_object()->volumes)
            if (v->is_model_part()) { ++ parts; first_part = v; }
        if (parts <= 1 && ! (first_part != nullptr && first_part->is_splittable()))
            needs_separated_components = false;
    }
    m_separated_body_bboxes.clear();
    for (Layer *layer : m_layers)
        layer->lslices_separated_component_ids.clear();
    if (needs_separated_components) {
        std::vector<const ExPolygons *> islands;
        islands.reserve(m_layers.size());
        for (const Layer *layer : m_layers)
            islands.emplace_back(&layer->lslices);
        size_t                           bodies = 0;
        std::vector<std::vector<size_t>> ids    = connected_bodies(islands, bodies, [this]() { m_print->throw_if_canceled(); });
        // Orca: Merge the bounding boxes of the islands of each body.
        m_separated_body_bboxes.assign(bodies, BoundingBox());
        for (size_t i = 0; i < m_layers.size(); ++ i) {
            Layer *layer = m_layers[i];
            for (size_t a = 0; a < layer->lslices.size(); ++ a)
                m_separated_body_bboxes[ids[i][a]].merge(layer->lslices_bboxes[a]);
            layer->lslices_separated_component_ids = std::move(ids[i]);
        }
    }

    // the following step needs to be done before combination because it may need
    // to remove only half of the combined infill
    this->bridge_over_infill();
    m_print->throw_if_canceled();

    // combine fill surfaces to honor the "infill every N layers" option
    this->combine_infill();
    m_print->throw_if_canceled();

#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
    for (size_t region_id = 0; region_id < this->num_printing_regions(); ++ region_id) {
        for (const Layer *layer : m_layers) {
            LayerRegion *layerm = layer->m_regions[region_id];
            layerm->export_region_slices_to_svg_debug("9_prepare_infill-final");
            layerm->export_region_fill_surfaces_to_svg_debug("9_prepare_infill-final");
        } // for each layer
    } // for each region
    for (const Layer *layer : m_layers) {
        layer->export_region_slices_to_svg_debug("9_prepare_infill-final");
        layer->export_region_fill_surfaces_to_svg_debug("9_prepare_infill-final");
    } // for each layer
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */

    this->set_done(posPrepareInfill);
}

void PrintObject::infill()
{
    // prerequisites
    this->prepare_infill();

    if (this->set_started(posInfill)) {
        m_print->set_status(35, L("Generating infill toolpath"));

        BOOST_LOG_TRIVIAL(debug) << "Filling layers in parallel - start";
        tbb::parallel_for(
            tbb::blocked_range<size_t>(0, m_layers.size()),
            [this](const tbb::blocked_range<size_t>& range) {
                for (size_t layer_idx = range.begin(); layer_idx < range.end(); ++ layer_idx) {
                    m_print->throw_if_canceled();
                    m_layers[layer_idx]->make_fills(&m_adaptive_fill_octrees, this->m_lightning_generator.get());
                }
            }
        );
        m_print->throw_if_canceled();
        BOOST_LOG_TRIVIAL(debug) << "Filling layers in parallel - end";
        /*  we could free memory now, but this would make this step not idempotent
        ### $_->fill_surfaces->clear for map @{$_->regions}, @{$object->layers};
        */
        this->set_done(posInfill);
    }
}

void PrintObject::ironing()
{
    if (this->set_started(posIroning)) {
        BOOST_LOG_TRIVIAL(debug) << "Ironing in parallel - start";
        tbb::parallel_for(
            // Ironing starting with layer 0 to support ironing all surfaces.
            tbb::blocked_range<size_t>(0, m_layers.size()),
            [this](const tbb::blocked_range<size_t>& range) {
                for (size_t layer_idx = range.begin(); layer_idx < range.end(); ++ layer_idx) {
                    m_print->throw_if_canceled();
                    m_layers[layer_idx]->make_ironing();
                }
            }
        );
        m_print->throw_if_canceled();
        BOOST_LOG_TRIVIAL(debug) << "Ironing in parallel - end";
        this->set_done(posIroning);
    }
}

void PrintObject::generate_support_material(bool with_belt_brim)
{
    if (this->set_started(posSupportMaterial)) {
        this->clear_support_layers();

        if(!has_support() && !m_print->get_no_check_flag()) {
            // BBS: pop a warning if objects have significant amount of overhangs but support material is not enabled
            // Note: we also need to pop warning if support is disabled and only raft is enabled
            m_print->set_status(50, L("Checking support necessity"));
            typedef std::chrono::high_resolution_clock clock_;
            typedef std::chrono::duration<double, std::ratio<1> > second_;
            std::chrono::time_point<clock_> t0{ clock_::now() };

            SupportNecessaryType sntype = this->is_support_necessary();

            double duration{ std::chrono::duration_cast<second_>(clock_::now() - t0).count() };
            BOOST_LOG_TRIVIAL(info) << std::fixed << std::setprecision(0) << "is_support_necessary takes " << duration << " secs.";

            if (sntype != NoNeedSupp) {
                std::map<SupportNecessaryType, std::string> messages = {
                    {SharpTail,L("It seems object %1% has floating regions. Please re-orient the object or enable support generation.")},
                    {Cantilever,L("It seems object %1% has a floating cantilever. Please re-orient the object or enable support generation.")},
                    {LargeOverhang,L("It seems object %1% has large overhangs. Please re-orient the object or enable support generation.")} };
                std::string warning_message = Slic3r::format(messages[sntype], this->model_object()->name);
                this->active_step_add_warning(PrintStateBase::WarningLevel::NON_CRITICAL, warning_message, PrintStateBase::SlicingNeedSupportOn);
            }

#if 0
            // Printing without supports. Empty layer means some objects or object parts are levitating,
            // therefore they cannot be printed without supports.
            for (const Layer *layer : m_layers)
                if (layer->empty())
                    throw Slic3r::SlicingError("Levitating objects cannot be printed without supports.");
#endif
        }

        if ((this->has_support() && m_layers.size() > 1) || (this->has_raft() && !m_layers.empty())) {
            m_print->set_status(50, L("Generating support"));

            this->_generate_support_material();
            m_print->throw_if_canceled();
        }
        // Orca: the tree support collision/avoidance caches and support nodes are only used while this step runs
        // (detect_overhangs() rebuilds them from scratch), so don't keep them resident until the next slice.
        this->clear_tree_support_preview_cache();
        // Belt brim rides here rather than in the brim step because its apron
        // prologue introduces print_z values below the object's first layer, and
        // those must exist before ToolOrdering is built at psWipeTower - one step
        // ahead of psSkirtBrim.  The brim options already invalidate
        // posSupportMaterial, so this needs no extra invalidation edges.
        m_belt_brim_pending = true;
        if (with_belt_brim)
            this->generate_belt_brim();
        this->set_done(posSupportMaterial);
    }
}

void PrintObject::generate_belt_brim()
{
    if (! m_belt_brim_pending)
        return;
    // belt_brim_obstacles() looks up the layers and support layers of every object
    // on the plate by print_z.  Another object's support step rebuilds those (and
    // temporarily shifts its layer Z values), so this must not overlap with it.
    make_belt_brim(*this);
    m_print->throw_if_canceled();
    m_belt_brim_pending = false;
}

void PrintObject::estimate_curled_extrusions()
{
    if (this->set_started(posEstimateCurledExtrusions)) {
        const auto any_region_enables = [this](ConfigOptionBoolsNullable PrintRegionConfig::*option) {
            return std::any_of(this->print()->m_print_regions.begin(), this->print()->m_print_regions.end(),
                               [option](const PrintRegion* region) { return any_enabled(region->config().*option); });
        };
        // Only the slowdown for curled perimeters reads the curled lines, and they stay empty unless some region has overhang speed on.
        if (any_region_enables(&PrintRegionConfig::enable_overhang_speed) &&
            any_region_enables(&PrintRegionConfig::slowdown_for_curled_perimeters)) {

            // Estimate curling of support material and add it to the malformaition lines of each layer
            float support_flow_width = support_material_flow(this, this->config().layer_height).width();
            SupportSpotsGenerator::Params params{this->print()->m_config.filament_type.values,
                                                 /*float(this->print()->default_object_config().inner_wall_acceleration.getFloat()),*/
                                                 this->config().raft_layers.getInt(), this->config().brim_type.value,
                                                 float(this->config().brim_width.getFloat())};
            SupportSpotsGenerator::estimate_malformations(this->layers(), params);
            m_print->throw_if_canceled();
        } else {
            for (Layer *layer : m_layers)
                layer->curled_lines.clear();
        }
        //this->set_done(posEstimateCurledExtrusions);
    }
}

// Orca: Separated body of the island containing a point of a layer, else of the island outline nearest within 1 mm, or -1.
static int separated_body_at(const Layer &layer, const Point &point)
{
    int    body = -1;
    double best = scaled<double>(1.);
    for (size_t i = 0; i < layer.lslices.size() && i < layer.lslices_separated_component_ids.size() && best > 0.; ++ i) {
        BoundingBox bbox = layer.lslices_bboxes[i];
        bbox.offset(coord_t(best));
        if (! bbox.contains(point))
            continue;
        const double dist = layer.lslices[i].contains(point) ? 0. : (layer.lslices[i].point_projection(point) - point).cast<double>().norm();
        if (dist < best) {
            best = dist;
            body = int(layer.lslices_separated_component_ids[i]);
        }
    }
    return body;
}

// Orca: The object mesh in the octree frame split by separated body. Each connected component goes to the body
// most of its sampled triangles lie on, sampled a layer height inside the solid at the layer nearest to them.
static std::vector<indexed_triangle_set> split_mesh_by_body(const PrintObject &object, const indexed_triangle_set &mesh, size_t num_bodies)
{
    const Eigen::Matrix3d             to_object = FillAdaptive::transform_to_world().toRotationMatrix();
    const double                      inset     = object.config().layer_height.value;
    std::vector<indexed_triangle_set> bodies(num_bodies);
    for (const indexed_triangle_set &component : its_split(mesh)) {
        std::vector<size_t> votes(num_bodies, 0);
        const size_t        step = std::max<size_t>(1, component.indices.size() / 8);
        for (size_t i = 0; i < component.indices.size(); i += step) {
            const stl_triangle_vertex_indices &tri = component.indices[i];
            const Vec3d a = component.vertices[tri[0]].cast<double>(), b = component.vertices[tri[1]].cast<double>(),
                        d = component.vertices[tri[2]].cast<double>();
            const Vec3d  normal = (b - a).cross(d - a);
            const double area2  = normal.norm();
            const Vec3d  c = to_object * ((a + b + d) / 3. - (area2 > 0. ? Vec3d(normal * (inset / area2)) : Vec3d::Zero()));
            size_t lo = 0, hi = object.layer_count();
            while (lo < hi) {
                const size_t mid = (lo + hi) / 2;
                if (object.get_layer(int(mid))->slice_z < c.z())
                    lo = mid + 1;
                else
                    hi = mid;
            }
            if (lo == object.layer_count() || (lo > 0 && c.z() - object.get_layer(int(lo) - 1)->slice_z < object.get_layer(int(lo))->slice_z - c.z()))
                -- lo;
            if (const int body = separated_body_at(*object.get_layer(int(lo)), Point(scaled<coord_t>(c.x()), scaled<coord_t>(c.y()))); body >= 0)
                ++ votes[body];
        }
        if (const auto best = std::max_element(votes.begin(), votes.end()); *best > 0)
            its_merge(bodies[best - votes.begin()], component);
    }
    return bodies;
}

FillAdaptive::RegionOctrees PrintObject::prepare_adaptive_infill_data(
    const std::vector<std::pair<const Surface *, const Layer *>> &surfaces_w_layer) const
{
    using namespace FillAdaptive;

    // Orca: Each region fills with the octrees of its own line spacing, shared by the regions of equal spacing.
    const std::vector<double>            line_spacing = adaptive_fill_line_spacing(*this);
    std::vector<std::pair<double, bool>> spacings; // Line spacing, support cubic.
    RegionOctrees                        octrees;
    octrees.region_set.assign(line_spacing.size(), -1);
    for (size_t region_id = 0; region_id < line_spacing.size(); ++ region_id)
        if (line_spacing[region_id] > 0.) {
            const std::pair<double, bool> spacing(line_spacing[region_id], this->printing_region(region_id).config().sparse_infill_pattern == ipSupportCubic);
            const auto                    it = std::find(spacings.begin(), spacings.end(), spacing);
            octrees.region_set[region_id]    = int(it - spacings.begin());
            if (it == spacings.end())
                spacings.push_back(spacing);
        }
    if (spacings.empty() || this->layers().empty())
        return {};
    octrees.sets.resize(spacings.size());

    indexed_triangle_set mesh = this->model_object()->raw_indexed_triangle_set();
    // Rotate mesh and build octree on it with axis-aligned (standart base) cubes.
    auto to_octree = transform_to_octree().toRotationMatrix();
    // Overhangs below are placed at Layer::bottom_z(), which includes the belt global Z offset.
    Transform3d object_trafo = this->trafo_sliced();
    object_trafo.translation().z() += m_belt_global_z_offset;
    its_transform(mesh, to_octree * object_trafo, true);

    // Triangulate internal bridging surfaces.
    std::vector<std::vector<Vec3d>> overhangs(std::max(surfaces_w_layer.size(), size_t(1)));
    // ^ make sure vector is not empty, even with no briding surfaces we still want to build the adaptive trees later, some continue normally
    tbb::parallel_for(tbb::blocked_range<int>(0, surfaces_w_layer.size()),
        [this, &to_octree, &overhangs, &surfaces_w_layer](const tbb::blocked_range<int> &range) {
            PRINT_OBJECT_TIME_LIMIT_MILLIS(PRINT_OBJECT_TIME_LIMIT_DEFAULT);
            for (int surface_idx = range.begin(); surface_idx < range.end(); ++surface_idx) {
                std::vector<Vec3d> &out = overhangs[surface_idx];
                m_print->throw_if_canceled();
                append(out, triangulate_expolygon_3d(surfaces_w_layer[surface_idx].first->expolygon,
                                                   float(surfaces_w_layer[surface_idx].second->bottom_z())));
                for (Vec3d &p : out)
                    p = (to_octree * p).eval();
            }
        });

    // Orca: Each body gets the octree it has when sliced on its own, from its own triangles, for each line spacing
    // its regions fill with. Body num_bodies stands for the whole object, which serves an object of a single body
    // and the surfaces of bodies that have no octree of their own.
    const size_t                           num_bodies = m_separated_body_bboxes.size();
    std::vector<std::pair<size_t, size_t>> to_build; // Set, body.
    std::vector<indexed_triangle_set>      body_meshes;
    std::vector<std::vector<Vec3d>>        body_overhangs(num_bodies);
    if (num_bodies > 1) {
        body_meshes = split_mesh_by_body(*this, mesh, num_bodies);
        for (size_t i = 0; i < surfaces_w_layer.size(); ++ i)
            if (const int body = separated_body_at(*surfaces_w_layer[i].second, surfaces_w_layer[i].first->expolygon.contour.points.front()); body >= 0)
                append(body_overhangs[body], overhangs[i]);
        std::vector<std::vector<char>> fills(spacings.size(), std::vector<char>(num_bodies + 1, false));
        for (const Layer *layer : m_layers)
            for (size_t region_id = 0; region_id < layer->regions().size() && region_id < octrees.region_set.size(); ++ region_id)
                if (const int set = octrees.region_set[region_id]; set >= 0)
                    for (const Surface &surface : layer->regions()[region_id]->fill_surfaces) {
                        const int body = separated_body_at(*layer, surface.expolygon.contour.points.front());
                        fills[set][body >= 0 && ! body_meshes[body].indices.empty() ? size_t(body) : num_bodies] = true;
                    }
        for (size_t set = 0; set < spacings.size(); ++ set) {
            octrees.sets[set].bodies.resize(num_bodies);
            for (size_t body = 0; body <= num_bodies; ++ body)
                if (fills[set][body])
                    to_build.emplace_back(set, body);
        }
    } else
        for (size_t set = 0; set < spacings.size(); ++ set)
            to_build.emplace_back(set, num_bodies);

    // and gather them.
    for (size_t i = 1; i < overhangs.size(); ++ i)
        append(overhangs.front(), std::move(overhangs[i]));

    tbb::parallel_for(tbb::blocked_range<size_t>(0, to_build.size()), [&](const tbb::blocked_range<size_t> &range) {
        for (size_t i = range.begin(); i < range.end(); ++ i) {
            m_print->throw_if_canceled();
            const auto [set, body] = to_build[i];
            const bool object      = body == num_bodies;
            (object ? octrees.sets[set].object : octrees.sets[set].bodies[body]) =
                build_octree(object ? mesh : body_meshes[body], object ? overhangs.front() : body_overhangs[body], spacings[set].first,
                             spacings[set].second);
        }
    });
    return octrees;
}

FillLightning::GeneratorPtr PrintObject::prepare_lightning_infill_data()
{
    bool has_lightning_infill = false;
    for (size_t region_id = 0; region_id < this->num_printing_regions(); ++region_id)
        if (const PrintRegionConfig& config = this->printing_region(region_id).config(); config.sparse_infill_density > 0 && config.sparse_infill_pattern == ipLightning) {
            has_lightning_infill = true;
            break;
        }

    return has_lightning_infill ? FillLightning::build_generator(std::as_const(*this), [this]() -> void { this->throw_if_canceled(); }) : FillLightning::GeneratorPtr();
}

AdaptiveInfillFields PrintObject::prepare_adaptive_infill_fields() const
{
    AdaptiveInfillFields fields;
    std::array<bool, size_t(AdaptiveInfillMode::Count)> modes{};
    for (size_t region_id = 0; region_id < this->num_printing_regions(); ++region_id)
        if (const PrintRegionConfig &config = this->printing_region(region_id).config();
            config.sparse_infill_density > 0 && config.sparse_infill_density < 100 && is_adaptive_infill_pattern(config.sparse_infill_pattern))
            modes[size_t(config.adaptive_infill_mode.value)] = true;
    modes[size_t(AdaptiveInfillMode::Disabled)] = false;
    if (std::find(modes.begin(), modes.end(), true) == modes.end() || m_layers.empty())
        return fields;

    std::vector<AdaptiveInfillField::Slice> slices;
    slices.reserve(m_layers.size());
    BoundingBox bbox;
    for (const Layer *layer : m_layers) {
        slices.push_back({layer->bottom_z(), layer->print_z, &layer->lslices});
        bbox.merge(get_extents(layer->lslices));
    }
    if (!bbox.defined)
        return fields;
    for (size_t mode = 0; mode < modes.size(); ++mode) {
        if (!modes[mode])
            continue;
        // Without a field, the infill falls back to the regular pattern.
        auto field = std::make_unique<AdaptiveInfillField>(slices, bbox, AdaptiveInfillMode(mode), [this]() { m_print->throw_if_canceled(); });
        if (!field->empty())
            fields[mode] = std::move(field);
    }
    return fields;
}

// #define DEBUG_BRIDGE_OVER_INFILL
#ifdef DEBUG_BRIDGE_OVER_INFILL
template<typename T> void debug_draw(std::string name, const T& a, const T& b, const T& c, const T& d)
{
        std::vector<std::string> colors = {"red", "green", "blue", "orange"};
    BoundingBox              bbox   = get_extents(a);
    bbox.merge(get_extents(b));
    bbox.merge(get_extents(c));
    bbox.merge(get_extents(d));
    bbox.offset(scale_(1.));
    ::Slic3r::SVG svg(debug_out_path(name.c_str()).c_str(), bbox);   
    svg.draw(a, colors[0], scale_(0.3));
    svg.draw(b, colors[1], scale_(0.23));
    svg.draw(c, colors[2], scale_(0.16));
    svg.draw(d, colors[3], scale_(0.10));
    svg.Close();
}
#endif

// Whether a fill surface of the layer with the given id prints at full density, by the density Fill.cpp gives its type, once
// bridge_over_infill() and combine_infill() have run.
static bool prints_dense(const Surface &surface, const PrintRegionConfig &region_config, const PrintObjectConfig &object_config, size_t layer_id)
{
    switch (surface.surface_type) {
    case stInternal: return region_config.sparse_infill_density.value == 100;
    case stTop: return region_config.top_surface_density.value == 100;
    case stBottom: return region_config.bottom_surface_density.value == 100;
    case stBottomBridge: return region_config.bridge_density.value == 100;
    case stInternalSolid:
        // Elephant foot compensation thins it on the layers just above the first, and combining infill leaves voids below
        // the top layer of each group.
        if (region_config.infill_combination.value ||
            (object_config.elefant_foot_layers_density.value < 100 && layer_id > 0 &&
             layer_id <= size_t(object_config.elefant_foot_compensation_layers.value)))
            return false;
        // Where it lies over sparse infill, bridge_over_infill() turns it into an internal bridge.
        [[fallthrough]];
    case stInternalBridge:
    case stSecondInternalBridge:
    case stInternalAfterExternalBridge:
        return region_config.bridge_density.value == 100 && object_config.internal_bridge_density.value == 100;
    default: return false;
    }
}

// This method applies bridge flow to the first internal solid layer above sparse infill.
void PrintObject::bridge_over_infill()
{
    BOOST_LOG_TRIVIAL(info) << "Bridge over infill - Start" << log_memory_info();
    struct CandidateSurface
    {
        CandidateSurface(const Surface     *original_surface,
                         int                layer_index,
                         Polygons           new_polys,
                         const LayerRegion *region,
                         double             bridge_angle)
            : original_surface(original_surface)
            , layer_index(layer_index)
            , new_polys(new_polys)
            , region(region)
            , bridge_angle(bridge_angle)
        {}
        const Surface     *original_surface;
        int                layer_index;
        Polygons           new_polys;
        const LayerRegion *region;
        double             bridge_angle;
    };

    std::map<size_t, std::vector<CandidateSurface>> surfaces_by_layer;
    // Orca:
    // Detect use of lightning infill. Moved earlier in the function to pass to the gather and filter surfaces threads.
    bool has_lightning_infill = false;
    for (size_t i = 0; i < this->num_printing_regions(); i++) {
        if (this->printing_region(i).config().sparse_infill_pattern == ipLightning) {
            has_lightning_infill = true;
            break;
        }
    }

    // SECTION to gather and filter surfaces for expanding, and then cluster them by layer
    {
        tbb::concurrent_vector<CandidateSurface> candidate_surfaces;
        tbb::parallel_for(tbb::blocked_range<size_t>(0, this->layers().size()), [po = static_cast<const PrintObject *>(this), &candidate_surfaces](tbb::blocked_range<size_t> r) {
            PRINT_OBJECT_TIME_LIMIT_MILLIS(PRINT_OBJECT_TIME_LIMIT_DEFAULT);
            for (size_t lidx = r.begin(); lidx < r.end(); lidx++) {
                const Layer *layer = po->get_layer(lidx);
                if (layer->lower_layer == nullptr) {
                    continue;
                }
                double spacing = layer->regions().front()->flow(frSolidInfill).scaled_spacing();
                // unsupported area will serve as a filter for polygons worth bridging.
                Polygons   unsupported_area;
                Polygons   lower_layer_solids;
                // Whether every fill surface of the lower layer prints at full density, which the early-out below needs. Kept
                // apart from the unchanged rule for what counts as a solid to expand.
                bool       dense_below = true;
                for (const LayerRegion *region : layer->lower_layer->regions()) {
                    Polygons fill_polys = to_polygons(region->fill_expolygons);
                    // initially consider the whole layer unsupported, but also gather solid layers to later cut off supported parts
                    unsupported_area.insert(unsupported_area.end(), fill_polys.begin(), fill_polys.end());
                    for (const Surface &surface : region->fill_surfaces) {
                        if (surface.surface_type != stInternal || region->region().config().sparse_infill_density.value == 100) {
                            Polygons p = to_polygons(surface.expolygon);
                            lower_layer_solids.insert(lower_layer_solids.end(), p.begin(), p.end());
                        }
                        dense_below = dense_below && prints_dense(surface, region->region().config(), po->config(), layer->lower_layer->id());
                    }
                }
                unsupported_area = closing(unsupported_area, float(SCALED_EPSILON));
                
                // Orca:
                // Don't filter small internal unsupported areas if the user has requested so.
                double expansion_multiplier = 3;
                if(po->config().dont_filter_internal_bridges.value !=ibfDisabled){
                    expansion_multiplier = 1;
                }
                // By expanding the lower layer solids, we avoid making bridges from the tiny internal overhangs that are (very likely) supported by previous layer solids
                // NOTE that we cannot filter out polygons worth bridging by their area, because sometimes there is a very small internal island that will grow into large hole
                lower_layer_solids = shrink(lower_layer_solids, 1 * spacing); // first remove thin regions that will not support anything
                // By shrinking the unsupported area, we avoid making bridges from narrow ensuring region along perimeters.
                unsupported_area   = shrink(unsupported_area, expansion_multiplier * spacing);
                // Then expand the solids back (opening), and further for parts supported by internal solids. Over a lower layer
                // printed at full density the expansion nearly always covers everything, which diff_expanded() proves at a
                // fraction of the cost. Where Clipper's own offset decimation folds a sliver of solid thinner than about 0.01
                // of the reach, about 16 µm here, its result may differ from the full expansion's; that is accepted.
                const float reach  = float((1 + expansion_multiplier) * spacing);
                unsupported_area   = dense_below ? diff_expanded(unsupported_area, lower_layer_solids, reach) :
                                                   diff(unsupported_area, expand(lower_layer_solids, reach));
                
                for (const LayerRegion *region : layer->regions()) {
                    SurfacesPtr region_internal_solids = region->fill_surfaces.filter_by_type(stInternalSolid);
                    for (const Surface *s : region_internal_solids) {
                        Polygons unsupported         = intersection(to_polygons(s->expolygon), unsupported_area);
                        
                        // Orca: If the user has selected to always support internal overhanging regions, no matter how small
                        // skip the filtering
                        if (po->config().dont_filter_internal_bridges.value == ibfNofilter){
                            // expand the unsupported area by 4x spacing to trigger internal bridging
                            unsupported = expand(unsupported, 4 * spacing);
                            candidate_surfaces.push_back(CandidateSurface(s, lidx, unsupported, region, 0));
                        }else{
                            // The following flag marks those surfaces, which overlap with unuspported area, but at least part of them is supported.
                            // These regions can be filtered by area, because they for sure are touching solids on lower layers, and it does not make sense to bridge their tiny overhangs
                            bool     partially_supported = area(unsupported) < area(to_polygons(s->expolygon)) - EPSILON;
                            if (!unsupported.empty() && (!partially_supported || area(unsupported) > 3 * 3 * spacing * spacing)) {
                                Polygons worth_bridging = intersection(to_polygons(s->expolygon), expand(unsupported, 4 * spacing));
                                // after we extracted the part worth briding, we go over the leftovers and merge the tiny ones back, to not brake the surface too much
                                for (const Polygon& p : diff(to_polygons(s->expolygon), expand(worth_bridging, spacing))) {
                                    double area = p.area();
                                    if (area < spacing * scale_(12.0) && area > spacing * spacing) {
                                        worth_bridging.push_back(p);
                                    }
                                }
                                worth_bridging = intersection(closing(worth_bridging, float(SCALED_EPSILON)), s->expolygon);
                                candidate_surfaces.push_back(CandidateSurface(s, lidx, worth_bridging, region, 0));
                                
#ifdef DEBUG_BRIDGE_OVER_INFILL
                                debug_draw(std::to_string(lidx) + "_candidate_surface_" + std::to_string(area(s->expolygon)),
                                           to_lines(region->layer()->lslices), to_lines(s->expolygon), to_lines(worth_bridging),
                                           to_lines(unsupported_area));
#endif
#ifdef DEBUG_BRIDGE_OVER_INFILL
                                debug_draw(std::to_string(lidx) + "_candidate_processing_" + std::to_string(area(unsupported)),
                                           to_lines(unsupported), to_lines(intersection(to_polygons(s->expolygon), expand(unsupported, 5 * spacing))),
                                           to_lines(diff(to_polygons(s->expolygon), expand(worth_bridging, spacing))),
                                           to_lines(unsupported_area));
#endif
                            }
                        }
                    }
                }
            }
        });

        for (const CandidateSurface &c : candidate_surfaces) {
            surfaces_by_layer[c.layer_index].push_back(c);
        }
    }

    // LIGHTNING INFILL SECTION - If lightning infill is used somewhere, we check the areas that are going to be bridges, and those that rely on the
    // lightning infill under them get expanded. This somewhat helps to ensure that most of the extrusions are anchored to the lightning infill at the ends.
    // It requires modifying this instance of print object in a specific way, so that we do not invalidate the pointers in our surfaces_by_layer structure.
    if (has_lightning_infill) {
        // Prepare backup data for the Layer Region infills. Before modfiyng the layer region, we backup its fill surfaces by moving! them into this map.
        // then a copy is created, modifiyed and passed to lightning infill generator. After generator is created, we restore the original state of the fills
        // again by moving the data from this map back to the layer regions. This ensures that pointers to surfaces stay valid.
        std::map<size_t, std::map<const LayerRegion *, SurfaceCollection>> backup_surfaces;
        for (size_t lidx = 0; lidx < this->layer_count(); lidx++) {
            backup_surfaces[lidx] = {};
        }

        // ORCA: Two-phase split (collect-then-apply) to eliminate a data race in
        // the original single-phase parallel_for, where iteration `lidx` read
        // m_layers[lidx-1]->regions()->fill_surfaces (its lower_layer) to compute
        // `lightning_fill`, while iteration `lidx-1`, on an adjacent TBB block,
        // was concurrently std::move-ing / emplace_back-ing into that same
        // SurfaceCollection.
        //
        // Semantic choice — read ORIGINAL surfaces in Phase 1:
        // The lower_layer that iteration `lidx` looks at is the *current* layer
        // for iteration `lidx-1`, which Phase 2 will modify. We therefore have to
        // pick whether Phase 1 sees that layer's pre-modification or
        // post-modification state. We deliberately use the original (pre-modification)
        // state, for two reasons:
        //   1. The gate is asking "does the layer below use lightning sparse
        //      infill?" — that's a property of the layer's configuration plus its
        //      original sparse-infill classification. Phase 2's edits only carve
        //      a small overhang-aligned slice of sparse into solid; they do not
        //      change whether the layer is using lightning. The realistic gate
        //      answer is the same either way.
        //   2. Each layer's solid expansion is meant to give its OWN lower_layer
        //      something to anchor lightning lines onto. Cascading the gate
        //      across layers ("skip mine because the layer below already did
        //      some") would invert that intent and force a serial Phase 2.
        // The original racy code didn't actually implement either choice
        // consistently — it returned whichever bytes happened to be in the
        // vector when the thread arrived. This split makes the behaviour
        // defined, deterministic across runs and platforms, and equivalent to
        // a clean sequential implementation that gathered all gates first and
        // then applied modifications.
        //
        // Phase 1: read-only — for each layer, determine whether its lower_layer
        // has any stInternal area inside a lightning-infill region. That's the
        // sole purpose of `lightning_fill` in the original code: a gate. Capture
        // it once into a per-layer bool, derived from the original (unmodified)
        // surfaces, so the gate is platform-independent and order-independent.
        std::vector<char> needs_lightning_expansion(this->layers().size(), 0);
        tbb::parallel_for(tbb::blocked_range<size_t>(0, this->layers().size()), [po = this, &surfaces_by_layer,
                                                                                 &needs_lightning_expansion](tbb::blocked_range<size_t> r) {
            PRINT_OBJECT_TIME_LIMIT_MILLIS(PRINT_OBJECT_TIME_LIMIT_DEFAULT);
            for (size_t lidx = r.begin(); lidx < r.end(); lidx++) {
                if (surfaces_by_layer.find(lidx) == surfaces_by_layer.end())
                    continue;
                const Layer *layer = po->get_layer(lidx);
                const Layer *lower_layer = layer->lower_layer;
                if (lower_layer == nullptr)
                    continue;
                for (const LayerRegion *region : lower_layer->regions()) {
                    if (region->region().config().sparse_infill_pattern == ipLightning
                        && ! region->fill_surfaces.filter_by_type(stInternal).empty()) {
                        needs_lightning_expansion[lidx] = 1;
                        break;
                    }
                }
            }
        });

        // Phase 2: write-only — each iteration mutates only m_layers[lidx]'s
        // fill_surfaces and never reads any other layer's surfaces. Different
        // iterations write to disjoint LayerRegion::fill_surfaces vectors, so
        // there is no aliasing between worker threads.
        tbb::parallel_for(tbb::blocked_range<size_t>(0, this->layers().size()), [po = this, &backup_surfaces,
                                                                                 &surfaces_by_layer,
                                                                                 &needs_lightning_expansion](tbb::blocked_range<size_t> r) {
            PRINT_OBJECT_TIME_LIMIT_MILLIS(PRINT_OBJECT_TIME_LIMIT_DEFAULT);
            for (size_t lidx = r.begin(); lidx < r.end(); lidx++) {
                if (! needs_lightning_expansion[lidx])
                    continue;

                Layer *layer = po->get_layer(lidx);

                for (LayerRegion *region : layer->regions()) {
                    backup_surfaces[lidx][region] = std::move(
                        region->fill_surfaces); // Make backup copy by move!! so that pointers in candidate surfaces stay valid
                    // Copy the surfaces back, this will make copy, but we will later discard it anyway
                    region->fill_surfaces = backup_surfaces[lidx][region];
                }

                for (LayerRegion *region : layer->regions()) {
                    ExPolygons sparse_infill = to_expolygons(region->fill_surfaces.filter_by_type(stInternal));
                    ExPolygons solid_infill  = to_expolygons(region->fill_surfaces.filter_by_type(stInternalSolid));

                    if (sparse_infill.empty()) {
                        break;
                    }
                    for (const auto &surface : surfaces_by_layer[lidx]) {
                        if (surface.region != region)
                            continue;
                        ExPolygons expansion = intersection_ex(sparse_infill, expand(surface.new_polys, scaled<float>(3.0)));
                        solid_infill.insert(solid_infill.end(), expansion.begin(), expansion.end());
                    }

                    solid_infill  = union_safety_offset_ex(solid_infill);
                    sparse_infill = diff_ex(sparse_infill, solid_infill);

                    region->fill_surfaces.remove_types({stInternalSolid, stInternal});
                    for (const ExPolygon &ep : solid_infill) {
                        region->fill_surfaces.surfaces.emplace_back(stInternalSolid, ep);
                    }
                    for (const ExPolygon &ep : sparse_infill) {
                        region->fill_surfaces.surfaces.emplace_back(stInternal, ep);
                    }
                }
            }
        });

        // Use the modified surfaces to generate expanded lightning anchors
        this->m_lightning_generator = this->prepare_lightning_infill_data();

        // And now restore carefully the original surfaces, again using move to avoid reallocation and preserving the validity of the
        // pointers in surface candidates
        for (size_t lidx = 0; lidx < this->layer_count(); lidx++) {
            Layer *layer = this->get_layer(lidx);
            for (LayerRegion *region : layer->regions()) {
                if (backup_surfaces[lidx].find(region) != backup_surfaces[lidx].end()) {
                    region->fill_surfaces = std::move(backup_surfaces[lidx][region]);
                }
            }
        }
    }

    std::map<size_t, Polylines> infill_lines;
    // SECTION to generate infill polylines
    {
        std::vector<std::pair<const Surface *, const Layer *>> surfaces_w_layer;
        for (const auto &pair : surfaces_by_layer) {
            for (const CandidateSurface &c : pair.second) {
                surfaces_w_layer.emplace_back(c.original_surface, c.region->m_layer);
            }
        }

        this->m_adaptive_fill_octrees = this->prepare_adaptive_infill_data(surfaces_w_layer);
        this->m_adaptive_infill_fields    = this->prepare_adaptive_infill_fields();

        std::vector<size_t> layers_to_generate_infill;
        for (const auto &pair : surfaces_by_layer) {
            assert(pair.first > 0);
            infill_lines[pair.first - 1] = {};
            layers_to_generate_infill.push_back(pair.first - 1);
        }

        tbb::parallel_for(tbb::blocked_range<size_t>(0, layers_to_generate_infill.size()), [po = static_cast<const PrintObject *>(this),
                                                                                            &layers_to_generate_infill,
                                                                                            &infill_lines](tbb::blocked_range<size_t> r) {
            PRINT_OBJECT_TIME_LIMIT_MILLIS(PRINT_OBJECT_TIME_LIMIT_DEFAULT);
            for (size_t job_idx = r.begin(); job_idx < r.end(); job_idx++) {
                size_t lidx = layers_to_generate_infill[job_idx];
                infill_lines.at(
                    lidx) = po->get_layer(lidx)->generate_sparse_infill_polylines_for_anchoring(&po->m_adaptive_fill_octrees,
                                                                                                po->m_lightning_generator.get());
            }
        });
#ifdef DEBUG_BRIDGE_OVER_INFILL
        for (const auto &il : infill_lines) {
            debug_draw(std::to_string(il.first) + "_infill_lines", to_lines(get_layer(il.first)->lslices), to_lines(il.second), {}, {});
        }
#endif
    }

    // cluster layers by depth needed for thick bridges. Each cluster is to be processed by single thread sequentially, so that bridges cannot appear one on another
    std::vector<std::vector<size_t>> clustered_layers_for_threads;
    float target_flow_height_factor = 0.9f;
    {
        std::vector<size_t> layers_with_candidates;
        std::map<size_t, Polygons> layer_area_covered_by_candidates;
        for (const auto& pair : surfaces_by_layer) {
            layers_with_candidates.push_back(pair.first);
            layer_area_covered_by_candidates[pair.first] = {};
        }

        // prepare inflated filter for each candidate on each layer. layers will be put into single thread cluster if they are close to each other (z-axis-wise)
        // and if the inflated AABB polygons overlap somewhere
        tbb::parallel_for(tbb::blocked_range<size_t>(0, layers_with_candidates.size()), [&layers_with_candidates, &surfaces_by_layer,
                                                                                         &layer_area_covered_by_candidates](
                                                                                            tbb::blocked_range<size_t> r) {
            PRINT_OBJECT_TIME_LIMIT_MILLIS(PRINT_OBJECT_TIME_LIMIT_DEFAULT);
            for (size_t job_idx = r.begin(); job_idx < r.end(); job_idx++) {
                size_t lidx = layers_with_candidates[job_idx];
                for (const auto &candidate : surfaces_by_layer.at(lidx)) {
                    Polygon candiate_inflated_aabb = get_extents(candidate.new_polys).inflated(scale_(7)).polygon();
                    layer_area_covered_by_candidates.at(lidx) = union_(layer_area_covered_by_candidates.at(lidx),
                                                                       Polygons{candiate_inflated_aabb});
                }
            }
        });

        // note: surfaces_by_layer is ordered map
        for (auto pair : surfaces_by_layer) {
            if (clustered_layers_for_threads.empty() ||
                this->get_layer(clustered_layers_for_threads.back().back())->print_z <
                    this->get_layer(pair.first)->print_z -
                        this->get_layer(pair.first)->regions()[0]->bridging_flow(frSolidInfill, true).height() * target_flow_height_factor -
                        EPSILON ||
                intersection(layer_area_covered_by_candidates[clustered_layers_for_threads.back().back()],
                             layer_area_covered_by_candidates[pair.first])
                    .empty()) {
                clustered_layers_for_threads.push_back({pair.first});
            } else {
                clustered_layers_for_threads.back().push_back(pair.first);
            }
        }

#ifdef DEBUG_BRIDGE_OVER_INFILL
        std::cout << "BRIDGE OVER INFILL CLUSTERED LAYERS FOR SINGLE THREAD" << std::endl;
        for (auto cluster : clustered_layers_for_threads) {
            std::cout << "CLUSTER: ";
            for (auto l : cluster) {
                std::cout << l << "  ";
            }
            std::cout << std::endl;
        }
#endif
    }

    // LAMBDA to gather areas with sparse infill deep enough that we can fit thick bridges there.
    auto gather_areas_w_depth = [target_flow_height_factor](const PrintObject *po, int lidx, float target_flow_height) {
        // Gather layers sparse infill areas, to depth defined by used bridge flow
        ExPolygons layers_sparse_infill{};
        ExPolygons not_sparse_infill{};
        double   bottom_z = po->get_layer(lidx)->print_z - target_flow_height * target_flow_height_factor - EPSILON;
        for (int i = int(lidx) - 1; i >= 0; --i) {
            // Stop iterating if layer is lower than bottom_z and at least one iteration was made
            const Layer *layer = po->get_layer(i);
            if (layer->print_z < bottom_z && i < int(lidx) - 1)
                break;

            for (const LayerRegion *region : layer->regions()) {
                bool has_low_density = region->region().config().sparse_infill_density.value < 100;
                for (const Surface &surface : region->fill_surfaces) {
                    if ((surface.surface_type == stInternal && has_low_density) || surface.surface_type == stInternalVoid ) {
                        layers_sparse_infill.push_back(surface.expolygon);
                    } else {
                        not_sparse_infill.push_back(surface.expolygon);
                    }
                }
            }
        }
        layers_sparse_infill = union_ex(layers_sparse_infill);
        layers_sparse_infill = closing_ex(layers_sparse_infill, float(SCALED_EPSILON));
        not_sparse_infill    = union_ex(not_sparse_infill);
        not_sparse_infill    = closing_ex(not_sparse_infill, float(SCALED_EPSILON));
        return diff(layers_sparse_infill, not_sparse_infill);
    };

    // Orca: Derive the fallback bridge direction from the supplied anchor geometry.
    // Pattern-specific angle selection belongs at the call site, where the supporting
    // layer and region are known; this helper must not override it with a base config angle.
    auto determine_bridging_angle = [](const Polygons &bridged_area, const Lines &anchors) {
        AABBTreeLines::LinesDistancer<Line> lines_tree(anchors);

        std::map<double, int> counted_directions;
        for (const Polygon &p : bridged_area) {
            double acc_distance = 0;
            for (int point_idx = 0; point_idx < int(p.points.size()) - 1; ++point_idx) {
                Vec2d  start        = p.points[point_idx].cast<double>();
                Vec2d  next         = p.points[point_idx + 1].cast<double>();
                Vec2d  v            = next - start; // vector from next to current
                double dist_to_next = v.norm();
                acc_distance += dist_to_next;
                if (acc_distance > scaled(2.0)) {
                    acc_distance = 0.0;
                    v.normalize();
                    int   lines_count = int(std::ceil(dist_to_next / scaled(2.0)));
                    float step_size   = dist_to_next / lines_count;
                    for (int i = 0; i < lines_count; ++i) {
                        Point a                   = (start + v * (i * step_size)).cast<coord_t>();
                        auto [distance, index, p] = lines_tree.distance_from_lines_extra<false>(a);
                        double angle = lines_tree.get_line(index).orientation();
                        if (angle > PI) {
                            angle -= PI;
                        }
                        angle += PI * 0.5;
                        counted_directions[angle]++;
                    }
                }
            }
        }

        std::pair<double, int> best_dir{0, 0};
        // sliding window accumulation
        for (const auto &dir : counted_directions) {
            int    score_acc          = 0;
            double dir_acc            = 0;
            double window_start_angle = dir.first - PI * 0.1;
            double window_end_angle   = dir.first + PI * 0.1;
            for (auto dirs_window = counted_directions.lower_bound(window_start_angle);
                 dirs_window != counted_directions.upper_bound(window_end_angle); dirs_window++) {
                dir_acc += dirs_window->first * dirs_window->second;
                score_acc += dirs_window->second;
            }
            // current span of directions is 0.5 PI to 1.5 PI (due to the aproach.). Edge values should also account for the
            //  opposite direction.
            if (window_start_angle < 0.5 * PI) {
                for (auto dirs_window = counted_directions.lower_bound(1.5 * PI - (0.5 * PI - window_start_angle));
                     dirs_window != counted_directions.end(); dirs_window++) {
                    dir_acc += (dirs_window->first - PI) * dirs_window->second;
                    score_acc += dirs_window->second;
                }
            }
            if (window_start_angle > 1.5 * PI) {
                for (auto dirs_window = counted_directions.begin();
                     dirs_window != counted_directions.upper_bound(window_start_angle - 1.5 * PI); dirs_window++) {
                    dir_acc += (dirs_window->first + PI) * dirs_window->second;
                    score_acc += dirs_window->second;
                }
            }

            if (score_acc > best_dir.second) {
                best_dir = {dir_acc / score_acc, score_acc};
            }
        }
        double bridging_angle = best_dir.first;
        if (bridging_angle == 0) {
            bridging_angle = 0.001;
        }

        return bridging_angle;
    };

    // Orca: Extend scan sections to the nearest anchors and reconstruct the bridge area.
    // scan_spacing controls boundary sampling independently of the extrusion spacing;
    // anchoring overlap and smoothing thresholds still use the physical bridging flow.
    auto construct_anchored_polygon = [](Polygons bridged_area, Lines anchors, const Flow &bridging_flow, double bridging_angle,
                                         coord_t scan_spacing, bool restore_anchors = false) {
        auto lines_rotate = [](Lines &lines, double cos_angle, double sin_angle) {
            for (Line &l : lines) {
                double ax = double(l.a.x());
                double ay = double(l.a.y());
                l.a.x()   = coord_t(round(cos_angle * ax - sin_angle * ay));
                l.a.y()   = coord_t(round(cos_angle * ay + sin_angle * ax));
                double bx = double(l.b.x());
                double by = double(l.b.y());
                l.b.x()   = coord_t(round(cos_angle * bx - sin_angle * by));
                l.b.y()   = coord_t(round(cos_angle * by + sin_angle * bx));
            }
        };

        auto segments_overlap = [](coord_t alow, coord_t ahigh, coord_t blow, coord_t bhigh) {
            return (alow >= blow && alow <= bhigh) || (ahigh >= blow && ahigh <= bhigh) || (blow >= alow && blow <= ahigh) ||
                   (bhigh >= alow && bhigh <= ahigh);
        };

        Polygons expanded_bridged_area{};
        double   aligning_angle = -bridging_angle + PI * 0.5;
        {
            polygons_rotate(bridged_area, aligning_angle);
            lines_rotate(anchors, cos(aligning_angle), sin(aligning_angle));
            BoundingBox bb_x = get_extents(bridged_area);
            BoundingBox bb_y = get_extents(anchors);

            const size_t n_vlines = (bb_x.max.x() - bb_x.min.x() + scan_spacing - 1) / scan_spacing;
            std::vector<Line> vertical_lines(n_vlines);
            for (size_t i = 0; i < n_vlines; i++) {
                // Orca: Sample the center of each reconstructed strip. Its edges lie
                // half a scan step away, even when the sampling is finer than extrusion.
                coord_t x           = bb_x.min.x() + (i + 0.5) * scan_spacing;
                coord_t y_min       = bb_y.min.y() - bridging_flow.scaled_spacing();
                coord_t y_max       = bb_y.max.y() + bridging_flow.scaled_spacing();
                vertical_lines[i].a = Point{x, y_min};
                vertical_lines[i].b = Point{x, y_max};
            }

            // The vertical lines only span the bridged area's x range, so anchors entirely outside it can never be
            // hit. Leaving them out gives the same intersections without building a tree over the whole layer's
            // boundary for every bridge.
            const coord_t scan_x_min = bb_x.min.x();
            const coord_t scan_x_max = bb_x.min.x() + coord_t(n_vlines) * scan_spacing;
            anchors.erase(std::remove_if(anchors.begin(), anchors.end(),
                                         [scan_x_min, scan_x_max](const Line &l) {
                                             return std::max(l.a.x(), l.b.x()) < scan_x_min || std::min(l.a.x(), l.b.x()) > scan_x_max;
                                         }),
                          anchors.end());
            auto anchors_and_walls_tree = AABBTreeLines::LinesDistancer<Line>{std::move(anchors)};
            auto bridged_area_tree      = AABBTreeLines::LinesDistancer<Line>{to_lines(bridged_area)};

            std::vector<std::vector<Line>> polygon_sections(n_vlines);
            for (size_t i = 0; i < n_vlines; i++) {
                auto area_intersections = bridged_area_tree.intersections_with_line<true>(vertical_lines[i]);
                for (int intersection_idx = 0; intersection_idx < int(area_intersections.size()) - 1; intersection_idx++) {
                    if (bridged_area_tree.outside(
                            (area_intersections[intersection_idx].first + area_intersections[intersection_idx + 1].first) / 2) < 0) {
                        polygon_sections[i].emplace_back(area_intersections[intersection_idx].first,
                                                         area_intersections[intersection_idx + 1].first);
                    }
                }
                auto anchors_intersections = anchors_and_walls_tree.intersections_with_line<true>(vertical_lines[i]);

                for (Line &section : polygon_sections[i]) {
                    // Orca: A repaired boundary may already overlap its anchor by one flow width.
                    // Include that overlap in the search so restoring rounded corners does not
                    // extend every already anchored section into the next sparse infill cell.
                    const coord_t overlap = restore_anchors ? bridging_flow.scaled_width() + SCALED_EPSILON : 0;
                    auto maybe_below_anchor = std::upper_bound(anchors_intersections.rbegin(), anchors_intersections.rend(), section.a + Point{0, overlap},
                                                               [](const Point &a, const std::pair<Point, size_t> &b) {
                                                                   return a.y() > b.first.y();
                                                               });
                    if (maybe_below_anchor != anchors_intersections.rend()) {
                        section.a = maybe_below_anchor->first;
                        section.a.y() -= bridging_flow.scaled_width() * (0.5 + 0.5);
                    }

                    auto maybe_upper_anchor = std::upper_bound(anchors_intersections.begin(), anchors_intersections.end(), section.b - Point{0, overlap},
                                                               [](const Point &a, const std::pair<Point, size_t> &b) {
                                                                   return a.y() < b.first.y();
                                                               });
                    if (maybe_upper_anchor != anchors_intersections.end()) {
                        section.b = maybe_upper_anchor->first;
                        section.b.y() += bridging_flow.scaled_width() * (0.5 + 0.5);
                    }
                }

                for (int section_idx = 0; section_idx < int(polygon_sections[i].size()) - 1; section_idx++) {
                    Line &section_a = polygon_sections[i][section_idx];
                    Line &section_b = polygon_sections[i][section_idx + 1];
                    if (segments_overlap(section_a.a.y(), section_a.b.y(), section_b.a.y(), section_b.b.y())) {
                        section_b.a = section_a.a.y() < section_b.a.y() ? section_a.a : section_b.a;
                        section_b.b = section_a.b.y() < section_b.b.y() ? section_b.b : section_a.b;
                        section_a.a = section_a.b;
                    }
                }

                polygon_sections[i].erase(std::remove_if(polygon_sections[i].begin(), polygon_sections[i].end(),
                                                         [](const Line &s) { return s.a == s.b; }),
                                          polygon_sections[i].end());
                std::sort(polygon_sections[i].begin(), polygon_sections[i].end(),
                          [](const Line &a, const Line &b) {
                              if (a == b) return false; // Ensure irreflexivity
                              return a.a.y() < b.b.y();
                          });
            }

            // Orca: Reconstruct the polygon from scan sections. At discontinuities and
            // strip starts/ends, use half the scan step for the X offsets; using half an
            // extrusion spacing would overlap the finer strips and distort curved anchors.
            struct TracedPoly
            {
                Points lows;
                Points highs;
            };

            std::vector<TracedPoly> current_traced_polys;
            for (const auto &polygon_slice : polygon_sections) {
                std::unordered_set<const Line *> used_segments;
                for (TracedPoly &traced_poly : current_traced_polys) {
                    auto candidates_begin = std::upper_bound(polygon_slice.begin(), polygon_slice.end(), traced_poly.lows.back(),
                                                             [](const Point &low, const Line &seg) { return seg.b.y() > low.y(); });
                    auto candidates_end   = std::upper_bound(polygon_slice.begin(), polygon_slice.end(), traced_poly.highs.back(),
                                                             [](const Point &high, const Line &seg) { return seg.a.y() > high.y(); });

                    bool segment_added = false;
                    for (auto candidate = candidates_begin; candidate != candidates_end && !segment_added; candidate++) {
                        if (used_segments.find(&(*candidate)) != used_segments.end()) {
                            continue;
                        }

                        if ((traced_poly.lows.back() - candidate->a).cast<double>().squaredNorm() <
                            36.0 * double(bridging_flow.scaled_spacing()) * bridging_flow.scaled_spacing()) {
                            traced_poly.lows.push_back(candidate->a);
                        } else {
                            traced_poly.lows.push_back(traced_poly.lows.back() + Point{scan_spacing / 2, 0});
                            traced_poly.lows.push_back(candidate->a - Point{scan_spacing / 2, 0});
                            traced_poly.lows.push_back(candidate->a);
                        }

                        if ((traced_poly.highs.back() - candidate->b).cast<double>().squaredNorm() <
                            36.0 * double(bridging_flow.scaled_spacing()) * bridging_flow.scaled_spacing()) {
                            traced_poly.highs.push_back(candidate->b);
                        } else {
                            traced_poly.highs.push_back(traced_poly.highs.back() + Point{scan_spacing / 2, 0});
                            traced_poly.highs.push_back(candidate->b - Point{scan_spacing / 2, 0});
                            traced_poly.highs.push_back(candidate->b);
                        }
                        segment_added = true;
                        used_segments.insert(&(*candidate));
                    }

                    if (!segment_added) {
                        // Orca: No section continues this strip; close at its right edge.
                        traced_poly.lows.push_back(traced_poly.lows.back() + Point{scan_spacing / 2, 0});
                        traced_poly.highs.push_back(traced_poly.highs.back() + Point{scan_spacing / 2, 0});
                        Polygon &new_poly = expanded_bridged_area.emplace_back(std::move(traced_poly.lows));
                        new_poly.points.insert(new_poly.points.end(), traced_poly.highs.rbegin(), traced_poly.highs.rend());
                        traced_poly.lows.clear();
                        traced_poly.highs.clear();
                    }
                }

                current_traced_polys.erase(std::remove_if(current_traced_polys.begin(), current_traced_polys.end(),
                                                          [](const TracedPoly &tp) { return tp.lows.empty(); }),
                                           current_traced_polys.end());

                for (const auto &segment : polygon_slice) {
                    if (used_segments.find(&segment) == used_segments.end()) {
                        TracedPoly &new_tp = current_traced_polys.emplace_back();
                        new_tp.lows.push_back(segment.a - Point{scan_spacing / 2, 0});
                        new_tp.lows.push_back(segment.a);
                        new_tp.highs.push_back(segment.b - Point{scan_spacing / 2, 0});
                        new_tp.highs.push_back(segment.b);
                    }
                }
            }

            // add not closed polys
            for (TracedPoly &traced_poly : current_traced_polys) {
                Polygon &new_poly = expanded_bridged_area.emplace_back(std::move(traced_poly.lows));
                new_poly.points.insert(new_poly.points.end(), traced_poly.highs.rbegin(), traced_poly.highs.rend());
            }
            expanded_bridged_area = union_safety_offset(expanded_bridged_area);
        }

        polygons_rotate(expanded_bridged_area, -aligning_angle);
        return expanded_bridged_area;
    };

    tbb::parallel_for(tbb::blocked_range<size_t>(0, clustered_layers_for_threads.size()), [po = static_cast<const PrintObject *>(this),
                                                                                           target_flow_height_factor, &surfaces_by_layer,
                                                                                           &clustered_layers_for_threads,
                                                                                           gather_areas_w_depth, &infill_lines,
                                                                                           determine_bridging_angle,
                                                                                           construct_anchored_polygon](
                                                                                              tbb::blocked_range<size_t> r) {
        PRINT_OBJECT_TIME_LIMIT_MILLIS(PRINT_OBJECT_TIME_LIMIT_DEFAULT);
        for (size_t cluster_idx = r.begin(); cluster_idx < r.end(); cluster_idx++) {
            for (size_t job_idx = 0; job_idx < clustered_layers_for_threads[cluster_idx].size(); job_idx++) {
                size_t       lidx  = clustered_layers_for_threads[cluster_idx][job_idx];
                const Layer *layer = po->get_layer(lidx);
                // this thread has exclusive access to all surfaces in layers enumerated in
                // clustered_layers_for_threads[cluster_idx]

                // Presort the candidate polygons. This will help choose the same angle for neighbournig surfaces, that
                // would otherwise compete over anchoring sparse infill lines, leaving one area unachored
                std::sort(surfaces_by_layer[lidx].begin(), surfaces_by_layer[lidx].end(),
                          [](const CandidateSurface &left, const CandidateSurface &right) {
                              auto a = get_extents(left.new_polys);
                              auto b = get_extents(right.new_polys);

                              if (a.min.x() == b.min.x()) {
                                  return a.min.y() < b.min.y();
                              };
                              return a.min.x() < b.min.x();
                          });
                if (surfaces_by_layer[lidx].size() > 2) {
                    Vec2d origin = get_extents(surfaces_by_layer[lidx].front().new_polys).max.cast<double>();
                    std::stable_sort(surfaces_by_layer[lidx].begin() + 1, surfaces_by_layer[lidx].end(),
                                     [origin](const CandidateSurface &left, const CandidateSurface &right) {
                                         auto a = get_extents(left.new_polys);
                                         auto b = get_extents(right.new_polys);

                                         return (origin - a.min.cast<double>()).squaredNorm() <
                                                (origin - b.min.cast<double>()).squaredNorm();
                                     });
                }

                // Gather deep infill areas, where thick bridges fit
                coordf_t spacing            = surfaces_by_layer[lidx].front().region->bridging_flow(frSolidInfill, true).scaled_spacing();
                coordf_t target_flow_height = surfaces_by_layer[lidx].front().region->bridging_flow(frSolidInfill, true).height() *
                                              target_flow_height_factor;
                Polygons deep_infill_area = gather_areas_w_depth(po, lidx, target_flow_height);

                {
                    // Now also remove area that has been already filled on lower layers by bridging expansion - For this
                    // reason we did the clustering of layers per thread.
                    Polygons filled_polyons_on_lower_layers;
                    double   bottom_z = layer->print_z - target_flow_height - EPSILON;
                    if (job_idx > 0) {
                        for (int lower_job_idx = job_idx - 1; lower_job_idx >= 0; lower_job_idx--) {
                            size_t       lower_layer_idx = clustered_layers_for_threads[cluster_idx][lower_job_idx];
                            const Layer *lower_layer     = po->get_layer(lower_layer_idx);
                            if (lower_layer->print_z >= bottom_z) {
                                for (const auto &c : surfaces_by_layer[lower_layer_idx]) {
                                    filled_polyons_on_lower_layers.insert(filled_polyons_on_lower_layers.end(), c.new_polys.begin(),
                                                                          c.new_polys.end());
                                }
                            } else {
                                break;
                            }
                        }
                    }
                    deep_infill_area = diff(deep_infill_area, filled_polyons_on_lower_layers);
                }

                deep_infill_area = expand(deep_infill_area, spacing * 1.5);

                // Now gather expansion polygons - internal infill on current layer, from which we can cut off anchors
                Polygons lightning_area;
                Polygons expansion_area;
                Polygons total_fill_area;
                Polygons total_top_area;
                for (const LayerRegion *region : layer->regions()) {
                    Polygons top_polys = to_polygons(region->fill_surfaces.filter_by_types({stTop}));
                    total_top_area.insert(total_top_area.end(), top_polys.begin(), top_polys.end());
                    Polygons internal_polys = to_polygons(region->fill_surfaces.filter_by_types({stInternal, stInternalSolid}));
                    expansion_area.insert(expansion_area.end(), internal_polys.begin(), internal_polys.end());
                    Polygons fill_polys = to_polygons(region->fill_expolygons);
                    total_fill_area.insert(total_fill_area.end(), fill_polys.begin(), fill_polys.end());
                    if (region->region().config().sparse_infill_pattern == ipLightning) {
                        Polygons l = to_polygons(region->fill_surfaces.filter_by_type(stInternal));
                        lightning_area.insert(lightning_area.end(), l.begin(), l.end());
                    }
                }
                total_fill_area   = closing(total_fill_area, float(SCALED_EPSILON));
                expansion_area    = closing(expansion_area, float(SCALED_EPSILON));
                expansion_area    = intersection(expansion_area, deep_infill_area);
                // A bridge reaching into a region of another filament would print that region's area in its own filament.
                std::map<unsigned int, Polygons> fill_area_by_filament;
                for (const LayerRegion *region : layer->regions())
                    append(fill_area_by_filament[region->region().extruder(frSolidInfill)], to_polygons(region->fill_expolygons));
                if (fill_area_by_filament.size() > 1) {
                    for (auto &filament_area : fill_area_by_filament)
                        filament_area.second = closing(filament_area.second, float(SCALED_EPSILON));
                } else
                    fill_area_by_filament.clear();
                // Orca: Preserve the real lower-layer anchors for every candidate in this
                // layer. Replacing this shared set for one pattern also changes later regions,
                // and synthetic straight lines can claim support where no infill is printed.
                const Polylines anchors = intersection_pl(infill_lines[lidx - 1], shrink(expansion_area, spacing));
                Polygons internal_unsupported_area = shrink(deep_infill_area, spacing * 4.5);

#ifdef DEBUG_BRIDGE_OVER_INFILL
                debug_draw(std::to_string(lidx) + "_" + std::to_string(cluster_idx) + "_" + std::to_string(job_idx) + "_" + "_total_area",
                           to_lines(total_fill_area), to_lines(expansion_area), to_lines(deep_infill_area), to_lines(anchors));
#endif

                std::vector<CandidateSurface> expanded_surfaces;
                expanded_surfaces.reserve(surfaces_by_layer[lidx].size());
                // The expanded fill boundary depends only on the bridging flow, and total_fill_area is not
                // modified below, so build it once per spacing rather than once per candidate. A layer split
                // into many candidates (e.g. by colour painting) otherwise repeats a layer-wide offset for each.
                std::map<coord_t, Polylines> boundary_by_spacing;
                // expansion_area is a clean, non-overlapping set, so cutting a bridge out of it only changes the
                // polygons near that bridge. The rest are passed through untouched instead of being fed to Clipper
                // with the whole layer again for every candidate.
                // Not `near`/`far`: the Windows headers still define those as macros, and they expand to
                // nothing, which turns the declaration below into an empty one.
                const auto split_near = [](const Polygons &polys, const BoundingBox &bbox, Polygons &rest) {
                    Polygons nearby;
                    for (const Polygon &p : polys)
                        (get_extents(p).overlap(bbox) ? nearby : rest).emplace_back(p);
                    return nearby;
                };
                for (const CandidateSurface &candidate : surfaces_by_layer[lidx]) {
                    const auto &region_config = candidate.region->region().config();
                    const bool turning_pattern = region_config.sparse_infill_pattern == ipHilbertCurve ||
                                                 region_config.sparse_infill_pattern == ipOctagramSpiral;
                    const Flow &flow              = candidate.region->bridging_flow(frSolidInfill, true);
                    const Polygons expanded_polys = expand(candidate.new_polys, flow.scaled_spacing());
                    // deep_infill_area and internal_unsupported_area cover the whole layer; only their part under
                    // this candidate can change the results, so they are clipped to its box first.
                    ExPolygons bridge_components;
                    if (!expanded_polys.empty())
                        bridge_components = intersection_ex(expanded_polys,
                                                            ClipperUtils::clip_clipper_polygons_with_subject_bbox(
                                                                deep_infill_area, get_extents(expanded_polys).inflated(SCALED_EPSILON)));
                    // Orca: Filter whole bridge areas so their holes remain holes.
                    bridge_components.erase(std::remove_if(bridge_components.begin(), bridge_components.end(),
                                                           [&internal_unsupported_area](const ExPolygon &component) {
                                                               return intersection_ex(component, ClipperUtils::clip_clipper_polygons_with_subject_bbox(
                                                                                                     internal_unsupported_area,
                                                                                                     get_extents(component).inflated(SCALED_EPSILON)))
                                                                   .empty();
                                                           }),
                                            bridge_components.end());
                    Polygons area_to_be_bridge = to_polygons(std::move(bridge_components));

                    if (area_to_be_bridge.empty())
                        continue;

                    // Not split like the cut of expansion_area below: the whole limiting area is grown by 30% of the spacing,
                    // which merges neighbouring polygons, and any of its boundary can anchor the bridge.
                    Polygons limiting_area = union_(area_to_be_bridge, expansion_area);

                    auto boundary_it = boundary_by_spacing.find(flow.scaled_spacing());
                    if (boundary_it == boundary_by_spacing.end())
                        boundary_it = boundary_by_spacing
                                          .emplace(flow.scaled_spacing(), to_polylines(expand(total_fill_area, 1.3f * flow.scaled_spacing())))
                                          .first;
                    Polylines boundary_plines = boundary_it->second;
                    {
                        Polylines limiting_plines = to_polylines(expand(limiting_area, 0.3f * flow.scaled_spacing()));
                        boundary_plines.insert(boundary_plines.end(), limiting_plines.begin(), limiting_plines.end());
                    }

#ifdef DEBUG_BRIDGE_OVER_INFILL
                    int r = rand();
                    debug_draw(std::to_string(lidx) + "_" + std::to_string(cluster_idx) + "_" + std::to_string(job_idx) + "_" +
                                   "_anchors_" + std::to_string(r),
                               to_lines(area_to_be_bridge), to_lines(boundary_plines), to_lines(anchors), to_lines(expansion_area));
#endif

                    double bridging_angle = -1.;
                    if (!anchors.empty() && turning_pattern) {
                        // Orca: Keep adjacent bridges over Hilbert/Octagram aligned despite
                        // their many local turning directions. Use the lower layer's rotation,
                        // since that is the infill supporting the bridge, not the current layer's.
                        for (const LayerRegion *lower_region : layer->lower_layer->regions()) {
                            // Orca: Apply the configured direction only if the same region has
                            // sparse infill below this bridge. A height modifier may put another
                            // pattern underneath, requiring the geometry-based fallback below.
                            if (&lower_region->region() != &candidate.region->region() ||
                                intersection(area_to_be_bridge, to_polygons(lower_region->fill_surfaces.filter_by_type(stInternal))).empty())
                                continue;
                            bridging_angle = calculate_infill_rotation_angle(po, layer->lower_layer->id(), region_config.infill_direction.value,
                                                                            region_config.sparse_infill_rotate_template.value) + 0.5 * PI;
                            // Orca: Apply model alignment as infill generation does, then normalize
                            // the undirected bridge angle to [0, PI), including negative rotations.
                            if (region_config.align_infill_direction_to_model) {
                                const auto &m = po->trafo().matrix();
                                bridging_angle += std::atan2(double(m(1, 0)), double(m(0, 0)));
                            }
                            bridging_angle = std::fmod(bridging_angle, PI);
                            if (bridging_angle < 0.)
                                bridging_angle += PI;
                            break;
                        }
                    }
                    // Orca: A different region below (e.g. a height modifier) needs the actual anchor
                    // directions. When there are no sparse anchors, use the expansion boundaries.
                    if (bridging_angle < 0.)
                        bridging_angle = determine_bridging_angle(area_to_be_bridge, to_lines(anchors.empty() ? boundary_plines : anchors));
                    
                    // Orca: Preserve the user's absolute or relative internal bridge angle
                    // override after automatic direction selection.
                    if (candidate.region->region().config().internal_bridge_angle.value > 0) {
                        const double custom_angle_rad   = Geometry::deg2rad(region_config.internal_bridge_angle.value);
                        if (region_config.relative_bridge_angle.value)
                            bridging_angle += custom_angle_rad;
                        else {
                            bridging_angle = custom_angle_rad;
                            if (region_config.align_infill_direction_to_model) {
                                auto m = po->trafo().matrix();
                                bridging_angle += std::atan2((double)m(1, 0), (double)m(0, 0));
                            }
                        }
                    }

                    // Orca: Changing the bridge direction must not change its physical supports.
                    // Extend to actual sparse infill or the existing boundary anchors, never to
                    // a synthetic grid that merely has the same nominal angle and spacing.
                    boundary_plines.insert(boundary_plines.end(), anchors.begin(), anchors.end());
                    if (!lightning_area.empty() && !intersection(area_to_be_bridge, lightning_area).empty()) {
                        boundary_plines = intersection_pl(boundary_plines, expand(area_to_be_bridge, scale_(10)));
                    }
                    // Orca: Use four samples per extrusion spacing for Hilbert/Octagram so the
                    // reconstructed boundary follows rounded anchors instead of cutting corners.
                    // Keep the original step for other patterns and at least one coordinate unit
                    // after integer division. This changes boundary accuracy, not infill density.
                    const coord_t scan_spacing = std::max(coord_t(1), flow.scaled_spacing() / (turning_pattern ? 4 : 1));
                    Polygons bridging_area = construct_anchored_polygon(area_to_be_bridge, to_lines(boundary_plines), flow, bridging_angle, scan_spacing);

                    // Check collision with other expanded surfaces
                    {
                        bool     reconstruct       = false;
                        Polygons          tmp_expanded_area = expand(bridging_area, 3.0 * flow.scaled_spacing());
                        const BoundingBox tmp_expanded_bbox = get_extents(tmp_expanded_area);
                        for (const CandidateSurface &s : expanded_surfaces) {
                            // Surfaces whose boxes miss each other cannot intersect, which is most pairs on a busy layer.
                            if (get_extents(s.new_polys).overlap(tmp_expanded_bbox) &&
                                !intersection(s.new_polys, tmp_expanded_area).empty()) {
                                bridging_angle = s.bridge_angle;
                                reconstruct    = true;
                                break;
                            }
                        }
                        if (reconstruct) {
                            // Orca: Retain the same sampling accuracy when matching a nearby
                            // bridge's direction; rebuilding must not lose the curved supports.
                            bridging_area = construct_anchored_polygon(area_to_be_bridge, to_lines(boundary_plines), flow, bridging_angle, scan_spacing);
                        }
                    }

                    // Orca: Keep fine details for better anchoring
                    // bridging_area         = opening(bridging_area, flow.scaled_spacing());
                    bridging_area          = opening(bridging_area, flow.scaled_spacing() * 0.75f);
                    bridging_area          = closing(bridging_area, flow.scaled_spacing());
                    // Orca: Opening/closing can pull rounded bridge ends away from their real
                    // supports. Restore those contacts after smoothing, preserving the cleaned
                    // area and the selected angle; do not smooth the restored contacts again.
                    if (turning_pattern && !bridging_area.empty()) {
                        bridging_area = union_(bridging_area, construct_anchored_polygon(bridging_area, to_lines(boundary_plines), flow,
                                                                                       bridging_angle, scan_spacing, true));
                    }
                    // Each of these meets one bridge with the whole layer, so the layer side is first cut down to the
                    // bridge's box (and expansion_area split as above); the result is the same.
                    if (!bridging_area.empty()) {
                        const BoundingBox bridging_bbox = get_extents(bridging_area).inflated(SCALED_EPSILON);
                        bridging_area = intersection(bridging_area, ClipperUtils::clip_clipper_polygons_with_subject_bbox(limiting_area, bridging_bbox));
                        bridging_area = intersection(bridging_area, ClipperUtils::clip_clipper_polygons_with_subject_bbox(total_fill_area, bridging_bbox));
                        if (!fill_area_by_filament.empty())
                            bridging_area = intersection(bridging_area,
                                                         ClipperUtils::clip_clipper_polygons_with_subject_bbox(
                                                             fill_area_by_filament.at(candidate.region->region().extruder(frSolidInfill)), bridging_bbox));
                        bridging_area = diff(bridging_area, ClipperUtils::clip_clipper_polygons_with_subject_bbox(total_top_area, bridging_bbox));
                    }
                    if (!bridging_area.empty()) {
                        Polygons       kept;
                        const Polygons cut = split_near(expansion_area, get_extents(bridging_area).inflated(SCALED_EPSILON), kept);
                        append(kept, diff(cut, bridging_area));
                        expansion_area = std::move(kept);
                    }

#ifdef DEBUG_BRIDGE_OVER_INFILL
                    debug_draw(std::to_string(lidx) + "_" + std::to_string(cluster_idx) + "_" + std::to_string(job_idx) + "_" + "_expanded_bridging" +  std::to_string(r),
                               to_lines(layer->lslices), to_lines(boundary_plines), to_lines(candidate.new_polys), to_lines(bridging_area));
#endif

                    expanded_surfaces.push_back(CandidateSurface(candidate.original_surface, candidate.layer_index, bridging_area,
                                                                 candidate.region, bridging_angle));
                }
                surfaces_by_layer[lidx].swap(expanded_surfaces);
                expanded_surfaces.clear();
            }
        }
    });

    BOOST_LOG_TRIVIAL(info) << "Bridge over infill - Directions and expanded surfaces computed" << log_memory_info();

    tbb::parallel_for(tbb::blocked_range<size_t>(0, this->layers().size()), [po = this, &surfaces_by_layer](tbb::blocked_range<size_t> r) {
        PRINT_OBJECT_TIME_LIMIT_MILLIS(PRINT_OBJECT_TIME_LIMIT_DEFAULT);
        for (size_t lidx = r.begin(); lidx < r.end(); lidx++) {
            if (surfaces_by_layer.find(lidx) == surfaces_by_layer.end() && surfaces_by_layer.find(lidx + 1) == surfaces_by_layer.end())
                continue;
            Layer *layer = po->get_layer(lidx);

            Polygons cut_from_infill{};
            if (surfaces_by_layer.find(lidx) != surfaces_by_layer.end()) {
                for (const auto &surface : surfaces_by_layer.at(lidx)) {
                    cut_from_infill.insert(cut_from_infill.end(), surface.new_polys.begin(), surface.new_polys.end());
                }
            }

            Polygons additional_ensuring_areas{};
            if (surfaces_by_layer.find(lidx + 1) != surfaces_by_layer.end()) {
                for (const auto &surface : surfaces_by_layer.at(lidx + 1)) {
                    auto additional_area = diff(surface.new_polys,
                                                shrink(surface.new_polys, surface.region->flow(frSolidInfill).scaled_spacing()));
                    additional_ensuring_areas.insert(additional_ensuring_areas.end(), additional_area.begin(), additional_area.end());
                }
            }

            for (LayerRegion *region : layer->regions()) {
                Surfaces new_surfaces;

                Polygons near_perimeters = to_polygons(union_safety_offset_ex(to_polygons(region->fill_surfaces.surfaces)));
                near_perimeters          = diff(near_perimeters, shrink(near_perimeters, region->flow(frSolidInfill).scaled_spacing()));
                ExPolygons additional_ensuring = intersection_ex(additional_ensuring_areas, near_perimeters);

                SurfacesPtr internal_infills = region->fill_surfaces.filter_by_type(stInternal);
                ExPolygons new_internal_infills = diff_ex(internal_infills, cut_from_infill);
                new_internal_infills            = diff_ex(new_internal_infills, additional_ensuring);
                for (const ExPolygon &ep : new_internal_infills) {
                    new_surfaces.emplace_back(stInternal, ep);
                }

                SurfacesPtr internal_solids = region->fill_surfaces.filter_by_type(stInternalSolid);
                if (surfaces_by_layer.find(lidx) != surfaces_by_layer.end()) {
                    for (const CandidateSurface &cs : surfaces_by_layer.at(lidx)) {
                        for (const Surface *surface : internal_solids) {
                            if (cs.original_surface == surface) {
                                Surface tmp{*surface, {}};
                                tmp.surface_type = stInternalBridge;
                                tmp.bridge_angle = cs.bridge_angle;
                                for (const ExPolygon &ep : union_ex(cs.new_polys)) {
                                    new_surfaces.emplace_back(tmp, ep);
                                }
                                break;
                            }
                        }
                    }
                }
                ExPolygons new_internal_solids = to_expolygons(internal_solids);
                new_internal_solids.insert(new_internal_solids.end(), additional_ensuring.begin(), additional_ensuring.end());
                new_internal_solids = diff_ex(new_internal_solids, cut_from_infill);
                new_internal_solids = union_safety_offset_ex(new_internal_solids);
                for (const ExPolygon &ep : new_internal_solids) {
                    new_surfaces.emplace_back(stInternalSolid, ep);
                }
                
#ifdef DEBUG_BRIDGE_OVER_INFILL
                debug_draw("Aensuring_" + std::to_string(reinterpret_cast<uint64_t>(&region)), to_polylines(additional_ensuring),
                           to_polylines(near_perimeters), to_polylines(to_polygons(internal_infills)),
                           to_polylines(to_polygons(internal_solids)));
                debug_draw("Aensuring_" + std::to_string(reinterpret_cast<uint64_t>(&region)) + "_new", to_polylines(additional_ensuring),
                           to_polylines(near_perimeters), to_polylines(to_polygons(new_internal_infills)),
                           to_polylines(to_polygons(new_internal_solids)));
#endif

                region->fill_surfaces.remove_types({stInternalSolid, stInternal});
                region->fill_surfaces.append(new_surfaces);
            }
        }
    });
    
    // ======================================================================================================================================
    // === ORCA: Create a second internal bridge layer above the first bridge layer. ========================================================
    // ======================================================================================================================================
    if ( this->m_config.enable_extra_bridge_layer == eblApplyToAll || this->m_config.enable_extra_bridge_layer == eblInternalBridgeOnly) {
        // ORCA: Two-phase to eliminate the same data race as the external-bridge
        // pass in detect_surfaces_type().
        //
        // Phase 1: read-only — for each layer, collect its stInternalBridge polygons and
        // the matching bridge angle into a per-layer cache.
        struct LayerBridgeCache {
            ExPolygons polys;
            double     angle = 0.0;
            float      offset_distance = 0.0f;
            bool       has_bridge = false;
        };
        // Guard against size_t underflow when the object has 0 or 1 layers — there is
        // no "layer above" to receive an extra bridge, so the whole pass is a no-op.
        const size_t last = (this->layers().size() < 2) ? 0 : this->layers().size() - 1;
        std::vector<LayerBridgeCache> caches(this->layers().size());

        tbb::parallel_for( tbb::blocked_range<size_t>(0, last), [this, &caches](const tbb::blocked_range<size_t>& r) {
            for (size_t lidx = r.begin(); lidx < r.end(); ++lidx) {
                Layer* layer = this->get_layer(lidx);
                LayerBridgeCache &cache = caches[lidx];

                if (!layer->regions().empty())
                
                    cache.offset_distance = layer->regions().front()->flow(frSolidInfill).scaled_width();
                for (LayerRegion *region : layer->regions()) {
                    for (const Surface &surf : region->fill_surfaces.surfaces) {
                        if (surf.surface_type == stInternalBridge) {
                            cache.polys.push_back(surf.expolygon);
                            cache.angle = surf.bridge_angle; // last bridge angle on this layer wins, matching prior behaviour
                            cache.has_bridge = true;
                        }
                    }
                }

                if (!cache.has_bridge || cache.polys.empty()) {
                    cache.has_bridge = false;
                    continue;
                }

                // Shrink-expand to remove trivial bridging areas
                cache.polys = offset_ex(shrink_ex(cache.polys, cache.offset_distance), cache.offset_distance);
                if (cache.polys.empty())
                    cache.has_bridge = false;
            }
        });

        // Phase 2: write — each iteration mutates only m_layers[lidx+1]->fill_surfaces and
        // pulls its bridge polygons from the precomputed cache. Different iterations never
        // touch the same fill_surfaces vector, so there is no aliasing between workers.
        tbb::parallel_for( tbb::blocked_range<size_t>(0, last), [this, &caches](const tbb::blocked_range<size_t>& r) {
            for (size_t lidx = r.begin(); lidx < r.end(); ++lidx)
            {
                const LayerBridgeCache &cache = caches[lidx];

                // If no bridging in this layer, continue with the next
                if (!cache.has_bridge || cache.polys.empty())
                    continue;

                // (C) If there is a next layer, identify overlapping stInternal & stInternalSolid areas and convert the overlap to stSecondInternalBridge
                if (lidx + 1 < this->layers().size()) {
                    Layer* next_layer = this->get_layer(lidx + 1);
                    
                    // second bridging angle is 90 degrees offset
                    
                    double bridging_angle_second = cache.angle + M_PI / 2.0;
                    // Union the bridging polygons
                    ExPolygons bridging_union = union_safety_offset_ex(cache.polys);
                    const float offset_distance = cache.offset_distance;

                    for (LayerRegion *next_region : next_layer->regions()) {
                        Surfaces next_new_surfaces;
                        Surfaces keep_surfaces;
                        
                        // 1) Do not modify (keep) anything that isn't stInternal or stInternalSolid
                        for (const Surface &s : next_region->fill_surfaces.surfaces) {
                            if ( (s.surface_type != stInternal) &&  (s.surface_type != stInternalSolid)) {
                                keep_surfaces.push_back(s);
                            }
                        }
                        
                        // 2) For stInternal & stInternalSolid surfaces, check if they overlap bridging_union
                        // 2a) Gather the next internal stInternalSolid surfaces first
                        SurfacesPtr next_internals = next_region->fill_surfaces.filter_by_types({ stInternal, stInternalSolid });
                        
                        // 2b) For every collected next stInternalSolid surface
                        for (const Surface *s : next_internals) {
                            // Intersect it with the current layer bridging polygons
                            ExPolygons overlap = intersection_ex( s->expolygon, bridging_union, ApplySafetyOffset::Yes );
                            
                            // Shrink + expand to remove trivial polygons
                            overlap = offset_ex(shrink_ex(overlap, offset_distance), offset_distance);
                            
                            // Overlapping portion found -> this will become the second internal bridge
                            if (!overlap.empty()) {
                                // Calculate leftover polygons = s->expolygon - bridging_union
                                ExPolygons leftover = diff_ex(s->expolygon, bridging_union, ApplySafetyOffset::Yes);
                                // Shrink + expand to remove trivial polygons
                                leftover = offset_ex(shrink_ex(leftover, offset_distance), offset_distance);
                                // ORCA: solid infill that neither opening keeps would leave a hole. Pieces sharing more than
                                // half a line of edge with the second bridge join it, and the rest are still dropped.
                                if (s->surface_type == stInternalSolid) {
                                    const ExPolygons bridge_grown = offset_ex(overlap, 2.f * float(SCALED_EPSILON));
                                    const double     min_contact  = 0.5 * double(offset_distance) * 2. * SCALED_EPSILON;
                                    for (ExPolygon &ep : diff_ex(diff_ex(s->expolygon, overlap), leftover))
                                        if (area(intersection_ex(ExPolygons{ ep }, bridge_grown)) > min_contact)
                                            overlap.emplace_back(std::move(ep));
                                    overlap = union_ex(overlap);
                                }

                                // Create second bridge surface
                                Surface tmp{*s, {}};
                                tmp.surface_type = stSecondInternalBridge;
                                tmp.bridge_angle = bridging_angle_second;

                                // Insert bridging polygons
                                for (const ExPolygon &ep : overlap) {
                                    next_new_surfaces.emplace_back(tmp, ep);
                                }

                                // Leftover polygons exist. Add them to the new surface maintaining their original attributes
                                if (!leftover.empty()) {
                                    ExPolygons unified_leftover = union_safety_offset_ex(leftover);
                                    for (const ExPolygon &ep : unified_leftover) {
                                        // keep same type / angle as original
                                        Surface leftover_surf{*s, {}};
                                        leftover_surf.surface_type = s->surface_type;
                                        leftover_surf.bridge_angle = s->bridge_angle;
                                        next_new_surfaces.emplace_back(leftover_surf, ep);
                                    }
                                }
                            }
                            else { // No overlapping portion found
                                // keep the surface intact
                                keep_surfaces.push_back(*s);
                            }
                        }
                        
                        // 3) Rebuild next_region surfaces
                        next_region->fill_surfaces.surfaces.clear();
                        next_region->fill_surfaces.append(keep_surfaces);
                        next_region->fill_surfaces.append(next_new_surfaces);
                    } // end for next_layer->regions
                } // end if next layer
            }
        }); // end parallel_for
        
        // =================================================================================================================
        // === ORCA: Interim workaround - for now the new stSecondInternalBridge surfaces are re-classified  ===============
        // === back to an internal bridge. As a starting point, this improves bridging reliability as it extrudes ==========
        // === two external bridge layers. However, TODO: Implement a new surface type throughout the codebase =============
        // =================================================================================================================
        for (size_t lidx = 0; lidx < this->layers().size(); ++lidx) {
            Layer* layer = this->get_layer(lidx);
            for (LayerRegion* region : layer->regions()) {
                for (Surface &surf : region->fill_surfaces.surfaces) {
                    if (surf.surface_type == stSecondInternalBridge) {
                        surf.surface_type = stInternalBridge;
                    }
                }
            }
        }
    }
    // ===========================================================================================
    // === ORCA: End of second bridging pass =====================================================
    // ===========================================================================================

    BOOST_LOG_TRIVIAL(info) << "Bridge over infill - End" << log_memory_info();

} // void PrintObject::bridge_over_infill()

struct POProfiler
{
    uint32_t duration1;
    uint32_t duration2;
};

void PrintObject::generate_support_preview()
{
    POProfiler profiler;

    boost::posix_time::ptime ts1 = boost::posix_time::microsec_clock::local_time();
    this->slice();
    boost::posix_time::ptime ts2 = boost::posix_time::microsec_clock::local_time();
    profiler.duration1 = (ts2 - ts1).total_milliseconds();

    this->generate_support_material();
    boost::posix_time::ptime ts3 = boost::posix_time::microsec_clock::local_time();
    profiler.duration2 = (ts3 - ts2).total_milliseconds();
}

void PrintObject::_generate_support_material()
{
    if (is_tree(m_config.support_type.value)) {
        TreeSupport tree_support(*this, m_slicing_params);
        tree_support.throw_on_cancel = [this]() { this->throw_if_canceled(); };
        tree_support.generate();
    }
    else {
        // The normal generator anchors its layer grid at the slicing frame origin
        // (SlicingParameters: first layer at first_print_layer_height, raft at
        // z = 0), so it has to see the object layers in that frame.  On a belt the
        // object layers carry the global Z offset (PrintObject::slice()), which is
        // negative for the leading half of the belt: a top contact below z = 0
        // then turns the intermediate-layer count negative and the generator
        // allocates layers until memory runs out.  Lift the offset off the object
        // layers and the belt floor for the duration of the run and put it back
        // on everything, including the new support layers, afterwards (organic
        // tree support is shifted the same way below).
        const double global_z = m_belt_global_z_offset;
        const bool   unshift  = std::abs(global_z) > EPSILON;
        auto shift_object_frame = [this, global_z](double sign) {
            for (Layer *layer : m_layers)
                layer->print_z += sign * global_z;
            m_slicing_params.belt_floor_z_shift += sign * global_z;
        };
        if (unshift)
            shift_object_frame(-1.);
        try {
            PrintObjectSupportMaterial support_material(this, m_slicing_params);
            support_material.generate(*this);
        } catch (...) {
            if (unshift)
                shift_object_frame(1.);
            throw;
        }
        if (unshift) {
            shift_object_frame(1.);
            for (SupportLayer *sl : m_support_layers)
                sl->print_z += global_z;
        }
    }
    // Global Z offset for support layers:
    // - Normal support: generated in the object frame above and shifted afterwards.
    // - Non-organic tree support (slim/strong/hybrid): plan_layer_heights() reads
    //   from globally-offset object layers, so support layers already have it.
    // - Organic tree support: generate_tree_support_3D() computes its own Z values
    //   independently and does NOT inherit the offset — apply it here.
    // Belt floor polygon clipping for non-organic tree support is done inside
    // draw_circles() before area_groups and toolpaths are built.
    if (is_tree(m_config.support_type.value) && std::abs(m_belt_global_z_offset) > EPSILON) {
        // Resolve effective support style (same logic as SupportParameters).
        auto style = m_config.support_style.value;
        if (style == smsDefault)
            style = smsTreeOrganic;
        if (style == smsTreeOrganic) {
            for (SupportLayer *sl : m_support_layers)
                sl->print_z += m_belt_global_z_offset;
        }
    }

}

SupportNecessaryType PrintObject::is_support_necessary()
{
    const double cantilevel_dist_thresh = scale_(6);

    TreeSupport tree_support(*this, m_slicing_params);
    tree_support.support_type = SupportType::stTreeAuto; // need to set support type to fully utilize the power of feature detection
    tree_support.detect_overhangs(true);
    this->clear_support_layers();
    if (tree_support.has_sharp_tails)
        return SharpTail;
    else if (tree_support.has_cantilever && tree_support.max_cantilever_dist > cantilevel_dist_thresh)
        return Cantilever;

    return NoNeedSupp;
}

} // namespace Slic3r

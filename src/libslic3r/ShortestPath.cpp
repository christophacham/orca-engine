#include "ShortestPath.hpp"
#include "ShortestPathInternal.hpp"
#include "ExtrusionEntity.hpp"
#include "ExtrusionEntityCollection.hpp"
#include "Point.hpp"
#include "libslic3r.h"

#include <Eigen/Core>
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <memory>
#include <utility>
#include <vector>

namespace Slic3r {

// Orca: Some support entities may contain empty nested paths, which cannot be reordered safely.
static bool extrusion_entity_has_endpoints(const ExtrusionEntity *entity)
{
    auto paths_have_endpoints = [](const ExtrusionPaths &paths) {
        return !paths.empty() &&
               !paths.front().polyline.points.empty() &&
               !paths.back().polyline.points.empty();
    };

    if (entity == nullptr)
        return false;
    if (const auto *collection = dynamic_cast<const ExtrusionEntityCollection *>(entity))
        return !collection->entities.empty() &&
               extrusion_entity_has_endpoints(collection->entities.front()) &&
               extrusion_entity_has_endpoints(collection->entities.back());
    if (const auto *path = dynamic_cast<const ExtrusionPath *>(entity))
        return !path->polyline.points.empty();
    if (const auto *multipath = dynamic_cast<const ExtrusionMultiPath *>(entity))
        return paths_have_endpoints(multipath->paths);
    if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(entity))
        return paths_have_endpoints(loop->paths);
    return true;
}


template<typename EntityPtr>
static std::vector<std::pair<size_t, bool>> chain_extrusion_entities_impl(const std::vector<EntityPtr> &entities, const Point *start_near, bool improve = false)
{
	auto segment_end_point = [&entities](size_t idx, bool first_point) -> Point { return first_point ? entities[idx]->first_point() : entities[idx]->last_point(); };
	auto could_reverse = [&entities](size_t idx) { const ExtrusionEntity *ee = entities[idx]; return ee->is_loop() || ee->can_reverse(); };
	std::vector<std::pair<size_t, bool>> out = chain_segments_greedy_constrained_reversals<Point, decltype(segment_end_point), decltype(could_reverse)>(segment_end_point, could_reverse, entities.size(), start_near);
	if (improve && out.size() > 1) {
		std::vector<Vec2d> end_points;
		std::vector<char>  reversible;
		end_points.reserve(2 * entities.size());
		reversible.reserve(entities.size());
		for (size_t idx = 0; idx < entities.size(); ++ idx) {
			end_points.emplace_back(segment_end_point(idx, true).template cast<double>());
			end_points.emplace_back(segment_end_point(idx, false).template cast<double>());
			reversible.emplace_back(could_reverse(idx));
		}
		Vec2d start = Vec2d::Zero();
		if (start_near != nullptr)
			start = start_near->cast<double>();
		if (entities.size() <= 8) {
			// Few paths are chained exactly; the local search below can stop short of the shortest chain.
			out = detail::chain_segments_exact(end_points, reversible, start_near != nullptr ? &start : nullptr);
		} else {
			detail::improve_chain_by_local_search(out, end_points, reversible, start_near != nullptr ? &start : nullptr);
			if (start_near != nullptr) {
				// The greedy chain can settle into a sweep that local moves cannot undo, which a nearest-next chain may avoid.
				std::vector<std::pair<size_t, bool>> nearest_next = detail::chain_nearest_next(end_points, reversible, start);
				if (detail::chain_travel(nearest_next, end_points, start) < detail::chain_travel(out, end_points, start) - SCALED_EPSILON) {
					detail::improve_chain_by_local_search(nearest_next, end_points, reversible, &start);
					out = std::move(nearest_next);
				}
			}
		}
	}
	for (std::pair<size_t, bool> &segment : out) {
		const ExtrusionEntity *ee = entities[segment.first];
		if (ee->is_loop())
			// Ignore reversals for loops, as the start point equals the end point.
			segment.second = false;
		// Is can_reverse() respected by the reversals?
		assert(ee->can_reverse() || ! segment.second);
	}
	return out;
}

std::vector<std::pair<size_t, bool>> chain_extrusion_entities(std::vector<ExtrusionEntity*> &entities, const Point *start_near)
{
	return chain_extrusion_entities_impl(entities, start_near);
}

// Orca: Reordering queries first_point() / last_point(); drop entities that cannot provide valid endpoints.
template<typename EntityPtr>
static void remove_entities_without_endpoints(std::vector<EntityPtr> &entities)
{
    entities.erase(std::remove_if(entities.begin(), entities.end(),
                                  [](const ExtrusionEntity *entity) { return !extrusion_entity_has_endpoints(entity); }),
                   entities.end());
}

void reorder_extrusion_entities(std::vector<ExtrusionEntity*> &entities, const std::vector<std::pair<size_t, bool>> &chain)
{
	assert(entities.size() == chain.size());
	std::vector<ExtrusionEntity*> out;
	out.reserve(entities.size());
    for (const std::pair<size_t, bool> &idx : chain) {
		assert(entities[idx.first] != nullptr);
        out.emplace_back(entities[idx.first]);
        if (idx.second)
			out.back()->reverse();
    }
    entities.swap(out);
}

void chain_and_reorder_extrusion_entities(std::vector<ExtrusionEntity*> &entities, const Point &start_near)
{
    remove_entities_without_endpoints(entities);
	reorder_extrusion_entities(entities, chain_extrusion_entities_impl(entities, &start_near, true));
}

void chain_and_reorder_extrusion_entities(std::vector<ExtrusionEntity*> &entities, const Point *start_near)
{
    remove_entities_without_endpoints(entities);
	reorder_extrusion_entities(entities, chain_extrusion_entities(entities, start_near));
}

void chain_and_reorder_extrusion_entities(std::vector<const ExtrusionEntity*> &entities, const Point &start_near,
                                          std::vector<std::unique_ptr<ExtrusionEntity>> &reversed_clones)
{
    remove_entities_without_endpoints(entities);
    std::vector<const ExtrusionEntity*> out;
    out.reserve(entities.size());
    for (const auto &[idx, reverse] : chain_extrusion_entities_impl(entities, &start_near, true)) {
        if (reverse) {
            ExtrusionEntity *clone = reversed_clones.emplace_back(entities[idx]->clone()).get();
            clone->reverse();
            out.emplace_back(clone);
        } else
            out.emplace_back(entities[idx]);
    }
    entities.swap(out);
}

std::vector<std::pair<size_t, bool>> chain_extrusion_paths(std::vector<ExtrusionPath> &extrusion_paths, const Point *start_near)
{
	auto segment_end_point = [&extrusion_paths](size_t idx, bool first_point) -> Point { return first_point ? extrusion_paths[idx].first_point() : extrusion_paths[idx].last_point(); };
	return chain_segments_greedy<Point, decltype(segment_end_point)>(segment_end_point, extrusion_paths.size(), start_near);
}

void reorder_extrusion_paths(std::vector<ExtrusionPath> &extrusion_paths, const std::vector<std::pair<size_t, bool>> &chain)
{
	assert(extrusion_paths.size() == chain.size());
	if(extrusion_paths.empty()) return;
	std::vector<ExtrusionPath> out;
	out.reserve(extrusion_paths.size());
    for (const std::pair<size_t, bool> &idx : chain) {
        out.emplace_back(std::move(extrusion_paths[idx.first]));
        if (idx.second)
			out.back().reverse();
    }
    extrusion_paths.swap(out);
}

void chain_and_reorder_extrusion_paths(std::vector<ExtrusionPath> &extrusion_paths, const Point *start_near)
{
	reorder_extrusion_paths(extrusion_paths, chain_extrusion_paths(extrusion_paths, start_near));
}

} // namespace Slic3r

#ifndef slic3r_FuzzySkinConfig_hpp_
#define slic3r_FuzzySkinConfig_hpp_

#include "libslic3r.h"
#include "PrintConfig.hpp"

#include <boost/container_hash/hash.hpp>
#include <cstddef>
#include <functional>

namespace Slic3r {

struct FuzzySkinConfig
{
    FuzzySkinType type;
    coord_t       thickness;
    coord_t       point_distance;
    bool          fuzzy_first_layer;
    NoiseType     noise_type;
    double        noise_scale;
    int           noise_octaves;
    double        noise_persistence;
    FuzzySkinMode mode;
    int           ripples_per_layer;
    double        ripple_offset;
    int           layers_between_ripple_offset;
    int           layer_id;

    bool operator==(const FuzzySkinConfig& r) const
    {
        return type == r.type
            && thickness == r.thickness
            && point_distance == r.point_distance
            && fuzzy_first_layer == r.fuzzy_first_layer
            && noise_type == r.noise_type
            && noise_scale == r.noise_scale
            && noise_octaves == r.noise_octaves
            && noise_persistence == r.noise_persistence
            && mode == r.mode
            && ripples_per_layer == r.ripples_per_layer
            && ripple_offset == r.ripple_offset
            && layers_between_ripple_offset == r.layers_between_ripple_offset;
    }

    bool operator!=(const FuzzySkinConfig& r) const { return !(*this == r); }
};

} // namespace Slic3r

namespace std {
template<> struct hash<Slic3r::FuzzySkinConfig>
{
    size_t operator()(const Slic3r::FuzzySkinConfig& c) const noexcept
    {
        std::size_t seed = std::hash<Slic3r::FuzzySkinType>{}(c.type);
        boost::hash_combine(seed, std::hash<coord_t>{}(c.thickness));
        boost::hash_combine(seed, std::hash<coord_t>{}(c.point_distance));
        boost::hash_combine(seed, std::hash<bool>{}(c.fuzzy_first_layer));
        boost::hash_combine(seed, std::hash<Slic3r::NoiseType>{}(c.noise_type));
        boost::hash_combine(seed, std::hash<double>{}(c.noise_scale));
        boost::hash_combine(seed, std::hash<int>{}(c.noise_octaves));
        boost::hash_combine(seed, std::hash<double>{}(c.noise_persistence));
        boost::hash_combine(seed, std::hash<Slic3r::FuzzySkinMode>{}(c.mode));
        boost::hash_combine(seed, std::hash<int>{}(c.ripples_per_layer));
        boost::hash_combine(seed, std::hash<double>{}(c.ripple_offset));
        boost::hash_combine(seed, std::hash<int>{}(c.layers_between_ripple_offset));
        return seed;
    }
};
} // namespace std

#endif // slic3r_FuzzySkinConfig_hpp_

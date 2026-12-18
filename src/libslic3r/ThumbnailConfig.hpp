#ifndef slic3r_ThumbnailConfig_hpp_
#define slic3r_ThumbnailConfig_hpp_

#include "Point.hpp"
#include "PrintConfig.hpp"
#include "enum_bitmask.hpp"

#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace Slic3r { class ConfigBase; }

namespace Slic3r {
    enum class ThumbnailError : int { InvalidVal, OutOfRange, InvalidExt };
    using ThumbnailErrors = enum_bitmask<ThumbnailError>;
    ENABLE_ENUM_BITMASK_OPERATORS(ThumbnailError);
}

namespace Slic3r::GCodeThumbnails {

std::string get_error_string(const ThumbnailErrors& errors);

typedef std::vector<std::pair<GCodeThumbnailsFormat, Vec2d>> GCodeThumbnailDefinitionsList;
std::pair<GCodeThumbnailDefinitionsList, ThumbnailErrors> make_and_check_thumbnail_list(const std::string& thumbnails_string, const std::string_view def_ext = "PNG");
std::pair<GCodeThumbnailDefinitionsList, ThumbnailErrors> make_and_check_thumbnail_list(const ConfigBase &config);

} // namespace Slic3r::GCodeThumbnails

#endif // slic3r_ThumbnailConfig_hpp_

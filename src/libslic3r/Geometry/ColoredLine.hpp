#ifndef slic3r_Geometry_ColoredLine_hpp_
#define slic3r_Geometry_ColoredLine_hpp_

#include <vector>

#include <boost/polygon/polygon.hpp>

#include "../Line.hpp"
#include "../Point.hpp"
#include "../libslic3r.h"

namespace Slic3r {

struct ColoredLine
{
    Line line;
    int  color;
    int  poly_idx       = -1;
    int  local_line_idx = -1;
};

using ColoredLines = std::vector<ColoredLine>;

} // namespace Slic3r

namespace boost::polygon {
template<> struct geometry_concept<Slic3r::ColoredLine>
{
    typedef segment_concept type;
};

template<> struct segment_traits<Slic3r::ColoredLine>
{
    typedef coord_t       coordinate_type;
    typedef Slic3r::Point point_type;

    static inline point_type get(const Slic3r::ColoredLine &line, const direction_1d &dir)
    {
        return dir.to_int() ? line.line.b : line.line.a;
    }
};
} // namespace boost::polygon

#endif // slic3r_Geometry_ColoredLine_hpp_

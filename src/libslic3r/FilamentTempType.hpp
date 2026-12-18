#ifndef slic3r_FilamentTempType_hpp_
#define slic3r_FilamentTempType_hpp_

#include <set>
#include <string>
#include <vector>

namespace Slic3r {

enum FilamentTempType {
    HighTemp = 0,
    LowTemp,
    HighLowCompatible,
    Undefine
};

enum FilamentCompatibilityType {
    Compatible,
    HighLowMixed,
    InvalidTemperatureRange
};

FilamentTempType get_filament_temp_type(const std::string& filament_type);
bool is_filaments_compatible(const std::vector<int>& filament_types);
int get_compatible_filament_type(const std::set<int>& filament_types);

} // namespace Slic3r

#endif // slic3r_FilamentTempType_hpp_

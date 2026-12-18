#include "FilamentTempType.hpp"
#include "MaterialType.hpp"

namespace Slic3r {

FilamentTempType get_filament_temp_type(const std::string& filament_type)
{
    // Range-based classification only: do not use filament_info.json.
    int min_temp, max_temp;
    if (MaterialType::get_temperature_range(filament_type, min_temp, max_temp)) {
        if (max_temp <= 250)
            return FilamentTempType::LowTemp;
        else if (max_temp < 280)
            return FilamentTempType::HighLowCompatible;
        else
            return FilamentTempType::HighTemp;
    }

    return Undefine;
}

bool is_filaments_compatible(const std::vector<int>& filament_types)
{
    bool has_high_temperature_filament = false;
    bool has_low_temperature_filament = false;

    for (const auto& type : filament_types) {
        if (type == FilamentTempType::HighTemp)
            has_high_temperature_filament = true;
        else if (type == FilamentTempType::LowTemp)
            has_low_temperature_filament = true;
    }

    if (has_high_temperature_filament && has_low_temperature_filament)
        return false;

    return true;
}

int get_compatible_filament_type(const std::set<int>& filament_types)
{
    bool has_high_temperature_filament = false;
    bool has_low_temperature_filament = false;

    for (const auto& type : filament_types) {
        if (type == FilamentTempType::HighTemp)
            has_high_temperature_filament = true;
        else if (type == FilamentTempType::LowTemp)
            has_low_temperature_filament = true;
    }

    if (has_high_temperature_filament && has_low_temperature_filament)
        return HighLowCompatible;
    else if (has_high_temperature_filament)
        return HighTemp;
    else if (has_low_temperature_filament)
        return LowTemp;
    return HighLowCompatible;
}

} // namespace Slic3r

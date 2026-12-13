#pragma once

#include "libslic3r/PrintConfig.hpp"

#include <string>

namespace orca_engine {

// profiles_dir is the bundled profiles tree. The other arguments are exact system
// preset names. Empty names use Orca's default printer and the printer's defaults.
Slic3r::DynamicPrintConfig load_presets(const std::string &profiles_dir, const std::string &printer,
                                       const std::string &filament, const std::string &process);

} // namespace orca_engine

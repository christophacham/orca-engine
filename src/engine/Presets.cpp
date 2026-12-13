#include "Presets.hpp"

#include "libslic3r/AppConfig.hpp"
#include "libslic3r/Config.hpp"
#include "libslic3r/Preset.hpp"
#include "libslic3r/PresetBundle.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/Utils.hpp"

#include <boost/filesystem/operations.hpp>
#include <boost/filesystem/path.hpp>
#include <boost/nowide/fstream.hpp>
#include <nlohmann/json.hpp>

#include <algorithm>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace orca_engine {
namespace {

using namespace Slic3r;
namespace fs = boost::filesystem;

// Only inspect the indexes for discovery. The native loader resolves the complete
// vendor trees, including non-instantiated parents, includes and library bases.
std::vector<PresetBundle::VendorSource> find_vendors(const fs::path &root, const std::string &printer,
                                                    const std::string &filament, const std::string &process)
{
    if (root.empty() || !fs::is_directory(root))
        throw std::runtime_error("Missing profiles directory: " + root.string());

    const std::string machine = printer.empty() ? PresetBundle::ORCA_DEFAULT_PRINTER_MODEL : printer;
    std::string first_vendor, machine_vendor, filament_vendor, process_vendor;
    const std::string library = PresetBundle::ORCA_FILAMENT_LIBRARY;
    for (const std::string &vendor : vendor_names_in(root)) {
        const fs::path index = root / (vendor + ".json");
        if (vendor == "blacklist" || vendor == library || !fs::is_regular_file(index))
            continue;
        boost::nowide::ifstream input(index.string());
        const auto manifest = nlohmann::json::parse(input, nullptr, false);
        if (!manifest.is_object())
            throw std::runtime_error("Invalid profile index: " + index.string());

        // A shared base name may appear in many manifests. Never load every
        // vendor for such a request. Only instantiated names are selectable.
        auto locate = [&](const char *key, const std::string &name, std::string &owner) {
            if (name.empty() || !owner.empty())
                return;
            auto entries = manifest.find(key);
            if (entries == manifest.end() || !entries->is_array())
                return;
            for (const auto &entry : *entries) {
                if (entry.at(BBL_JSON_KEY_NAME) == name) {
                    owner = vendor;
                    break;
                }
            }
        };
        auto machines = manifest.find(BBL_JSON_KEY_MACHINE_LIST);
        if (first_vendor.empty() && machines != manifest.end() && !machines->empty())
            first_vendor = vendor;
        locate(BBL_JSON_KEY_MACHINE_LIST, machine, machine_vendor);
        locate(BBL_JSON_KEY_FILAMENT_LIST, filament, filament_vendor);
        locate(BBL_JSON_KEY_PROCESS_LIST, process, process_vendor);
        if (!machine_vendor.empty() && (filament.empty() || !filament_vendor.empty()) && (process.empty() || !process_vendor.empty()))
            break;
    }
    if (machine_vendor.empty()) {
        if (!printer.empty())
            throw std::invalid_argument("Unknown printer preset: " + printer);
        if (first_vendor.empty())
            throw std::runtime_error("No printer profiles in " + root.string());
        machine_vendor = first_vendor;
    }
    std::set<std::string> names{machine_vendor, filament_vendor, process_vendor};
    if (fs::is_regular_file(root / (library + ".json")))
        names.insert(library);
    std::vector<PresetBundle::VendorSource> vendors;
    for (const auto &name : names)
        if (!name.empty())
            vendors.push_back({name, root});
    return vendors;
}

// select_preset_by_name silently falls back to a visible GUI preset on a miss.
// Select by index so only a compatible, instantiated system preset can be used.
template<class Compatible>
PresetWithVendorProfile select_preset(PresetCollection &collection, const std::string &kind, const std::string &requested,
                                      const std::string &preferred, Compatible compatible)
{
    auto select = [&](PresetCollection::Iterator it) {
        return collection.get_preset_with_vendor_profile(collection.select_preset(it - collection.lbegin()));
    };
    const auto &name = requested.empty() ? preferred : requested;
    auto match = std::find_if(collection.begin(), collection.end(), [&](const Preset &p) { return p.name == name; });
    if (match != collection.end() && compatible(collection.get_preset_with_vendor_profile(*match)))
        return select(match);
    if (!requested.empty()) {
        if (match == collection.end())
            throw std::invalid_argument("Unknown " + kind + " preset: " + requested);
        throw std::invalid_argument("Incompatible " + kind + " preset: " + requested);
    }

    auto fallback = collection.end();
    for (auto it = collection.begin(); it != collection.end(); ++it) {
        if (!compatible(collection.get_preset_with_vendor_profile(*it)))
            continue;
        if (collection.type() != Preset::TYPE_FILAMENT || it->alias == "Generic PLA")
            return select(it);
        if (fallback == collection.end())
            fallback = it;
    }
    if (fallback != collection.end())
        return select(fallback);
    throw std::runtime_error("No compatible " + kind + " preset for this selection");
}

} // namespace

Slic3r::DynamicPrintConfig load_presets(const std::string &profiles_dir, const std::string &printer,
                                       const std::string &filament, const std::string &process)
{
    using namespace Slic3r;
    const auto vendors = find_vendors(profiles_dir, printer, filament, process);
    PresetBundle bundle;
    const auto result = bundle.load_vendors(vendors, ForwardCompatibilitySubstitutionRule::Disable, /*allow_cache=*/false);
    if (!result.second.empty())
        throw std::runtime_error("Could not load system profiles: " + result.second);
    if (bundle.error_count() != 0)
        throw std::runtime_error("Invalid system profiles in " + profiles_dir);

    // This rebuilds the alias exclusions that let a tuned filament supersede
    // its @System counterpart. No user configuration is read or saved.
    bundle.load_installed_printers(AppConfig{});
    bundle.normalize_compatible_presets();

    const auto machine = select_preset(bundle.printers, "printer", printer, PresetBundle::ORCA_DEFAULT_PRINTER_MODEL,
        [](const auto &p) { return p.preset.printer_technology() == ptFFF; });
    const auto &config = machine.preset.config;
    // A requested material may constrain the process. With no explicit
    // material, choose the process first and then its compatible filament.
    std::optional<PresetWithVendorProfile> material;
    if (!filament.empty())
        material.emplace(select_preset(bundle.filaments, "filament", filament, {},
            [&](const auto &p) { return is_compatible_with_printer(p, machine); }));
    const auto print = select_preset(bundle.prints, "process", process, config.opt_string("default_print_profile"),
        [&](const auto &p) {
            return is_compatible_with_printer(p, machine) && (!material || is_compatible_with_print(*material, p, machine));
        });
    if (!material) {
        const auto &defaults = config.option<ConfigOptionStrings>("default_filament_profile")->values;
        select_preset(bundle.filaments, "filament", {}, defaults.empty() ? PresetBundle::ORCA_DEFAULT_FILAMENT : defaults.front(),
            [&](const auto &p) { return is_compatible_with_printer(p, machine) && is_compatible_with_print(p, print, machine); });
    }

    // One material on the first tool. Use that tool's declared volume type
    // when full_config collapses multi-variant printer and filament settings.
    bundle.filament_presets = {bundle.filaments.get_selected_preset_name()};
    bundle.set_num_filaments(1);
    bundle.reset_default_nozzle_volume_type();
    auto &map = bundle.project_config.option<ConfigOptionInts>("filament_map")->values;
    return bundle.full_config(true, map, bundle.get_default_nozzle_volume_types_for_filaments(map));
}

} // namespace orca_engine

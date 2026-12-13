#include "Presets.hpp"

#include "libslic3r/Arrange.hpp"
#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/BuildVolume.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/Config.hpp"
#include "libslic3r/Exception.hpp"
#include "libslic3r/Format/ProjectStrategy.hpp"
#include "libslic3r/Format/bbs_3mf.hpp"
#include "libslic3r/GCode/GCodeProcessor.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/ModelArrange.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/Preset.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/PrintBase.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/Utils.hpp"

#include <boost/algorithm/string/case_conv.hpp>
#include <boost/filesystem/file_status.hpp>
#include <boost/filesystem/operations.hpp>
#include <boost/filesystem/path.hpp>
#include <boost/log/core.hpp>
#include <boost/nowide/args.hpp>
#include <boost/nowide/filesystem.hpp>
#include <boost/nowide/fstream.hpp>
#include <boost/system/error_code.hpp>
#include <nlohmann/json.hpp>

#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

namespace {
using namespace Slic3r;
using nlohmann::json;
namespace fs = boost::filesystem;

struct Arguments {
    bool slice;
    std::string input, output, profiles, printer, filament, process, settings;
    int plate = 1;
};

Arguments parse_arguments(int argc, char **argv)
{
    if (argc < 2 || (std::string(argv[1]) != "slice" && std::string(argv[1]) != "validate"))
        throw std::runtime_error("Expected slice or validate");

    Arguments args;
    args.slice = std::string(argv[1]) == "slice";
    std::string plate;
    std::map<std::string, std::string *> options{
        {"--input", &args.input},       {"--output", &args.output},     {"--profiles", &args.profiles},
        {"--printer", &args.printer},   {"--filament", &args.filament}, {"--process", &args.process},
        {"--settings", &args.settings}, {"--plate", &plate}
    };
    for (int i = 2; i < argc; i += 2) {
        auto it = options.find(argv[i]);
        if (it == options.end())
            throw std::runtime_error("Unknown or repeated option " + std::string(argv[i]));
        if (i + 1 == argc || !*argv[i + 1] || std::string(argv[i + 1]).rfind("--", 0) == 0)
            throw std::runtime_error("Missing value for " + it->first);
        *it->second = argv[i + 1];
        options.erase(it);
    }
    if (args.input.empty() || args.profiles.empty())
        throw std::runtime_error("--input and --profiles are required");
    if (args.slice && args.output.empty())
        throw std::runtime_error("slice requires --output");
    if (!plate.empty()) {
        const auto end = plate.data() + plate.size();
        const auto result = std::from_chars(plate.data(), end, args.plate);
        if (result.ec != std::errc{} || result.ptr != end || args.plate < 1)
            throw std::runtime_error("--plate must be a positive integer");
    }
    const auto ext = boost::algorithm::to_lower_copy(fs::path(args.input).extension().string());
    if (ext != ".stl" && ext != ".obj" && ext != ".3mf")
        throw std::runtime_error("Expected an STL, OBJ or 3MF input file");
    if (!fs::is_regular_file(args.input) || !fs::is_directory(args.profiles))
        throw std::runtime_error("Input file or profiles directory does not exist");
    if (!args.settings.empty() && !fs::is_regular_file(args.settings))
        throw std::runtime_error("Settings file does not exist");
    if (args.slice) {
        args.output = fs::absolute(args.output).string();
        if (!fs::is_directory(fs::path(args.output).parent_path()) || fs::is_symlink(args.output) ||
            (fs::exists(args.output) && (!fs::is_regular_file(args.output) || fs::equivalent(args.input, args.output) ||
                                         (!args.settings.empty() && fs::equivalent(args.settings, args.output)))))
            throw std::runtime_error("Invalid output path");
    }
    return args;
}

// Both the project importer and G-code exporter need scratch files. Stage on the
// destination filesystem so a successful export can be published with one rename.
struct Workspace {
    fs::path path;

    explicit Workspace(const Arguments &args)
    {
        const fs::path root = args.slice ? fs::path(args.output).parent_path() : fs::temp_directory_path();
        path = root / fs::unique_path(".orca-engine-%%%%-%%%%-%%%%-%%%%");
        if (!fs::create_directory(path))
            throw std::runtime_error("Could not create temporary directory");
    }

    ~Workspace()
    {
        boost::system::error_code ignored;
        fs::remove_all(path, ignored);
    }
};

struct Project {
    DynamicPrintConfig config;
    PlateDataPtrs plates;
    std::vector<Preset *> presets;

    ~Project()
    {
        release_PlateData_list(plates);
        for (auto *preset : presets)
            delete preset;
    }
};

bool reserved_option(const std::string &key)
{
    return key == "post_process" || key == "filename_format" || key == "bed_custom_texture" ||
           key == "bed_custom_model" || key.rfind("printhost_", 0) == 0 || key.rfind("print_host", 0) == 0;
}

std::string scalar_value(const json &value, const ConfigOptionDef &def)
{
    if (!value.is_string() && !value.is_number() && !value.is_boolean())
        throw std::runtime_error("Expected a string, number or boolean");
    std::string text = value.is_string() ? value.get<std::string>() :
                       value.is_boolean() ? (value.get<bool>() ? "1" : "0") : value.dump();

    // Some native vector deserializers accept a numeric prefix or turn a bad
    // element into zero. Check every number before handing it to the slicer.
    const int type = def.type & ~coVectorType;
    if (text == "nil" && def.nullable)
        return text;
    if (def.type == coPoints || def.type == coPointsGroups) {
        // The legacy project reader accepts partial coordinates. API overrides
        // must describe complete points so a typo cannot move the bed origin.
        std::istringstream points(text);
        for (;;) {
            double x, y;
            char separator;
            if (!(points >> x >> separator >> y) || separator != 'x' || !std::isfinite(x) || !std::isfinite(y))
                throw std::runtime_error("Expected a finite XxY coordinate");
            points >> std::ws;
            if (points.eof())
                break;
            points.get(separator);
            if (separator != ',' && !(def.type == coPointsGroups && separator == '#'))
                throw std::runtime_error("Invalid coordinate separator");
        }
    }
    if (type == coBool && text != "0" && text != "1")
        throw std::runtime_error("Expected a boolean or 0/1");
    if (type == coEnum && text.empty())
        throw std::runtime_error("Expected an enum value");
    if (type == coInt || type == coFloat || type == coFloatOrPercent || type == coPercent) {
        std::istringstream stream(text);
        int integer;
        double number;
        if (type == coInt) {
            if (!(stream >> integer))
                throw std::runtime_error("Expected an integer");
        } else if (!(stream >> number) || !std::isfinite(number)) {
            throw std::runtime_error("Expected a finite number");
        }
        if ((type == coFloatOrPercent || type == coPercent) && stream.peek() == '%')
            stream.get();
        if (stream.peek() != std::char_traits<char>::eof())
            throw std::runtime_error("Unexpected characters after number");
    }
    return text;
}

void apply_settings(DynamicPrintConfig &config, const std::string &path)
{
    if (path.empty())
        return;
    boost::nowide::ifstream file(path);
    if (!file)
        throw std::runtime_error("Cannot open settings file");
    const auto settings = json::parse(file);
    if (!settings.is_object())
        throw std::runtime_error("Settings must be a JSON object");

    for (auto it = settings.begin(); it != settings.end(); ++it) {
        const std::string &key = it.key();
        const auto *def = print_config_def.get(key);
        if (!def || def->printer_technology == ptSLA || reserved_option(key))
            throw std::runtime_error("Unknown or disallowed setting " + key);
        try {
            std::vector<std::string> values;
            if (it->is_array()) {
                if (!(def->type & coVectorType))
                    throw std::runtime_error("Expected a scalar value");
                if (it->empty()) {
                    const auto *defaults = dynamic_cast<const ConfigOptionVectorBase *>(def->default_value.get());
                    if (!defaults || !defaults->empty())
                        throw std::runtime_error("Expected at least one element");
                    config.option(key, true)->set(defaults);
                    continue;
                }
                for (const auto &value : *it)
                    values.push_back(scalar_value(value, *def));
            } else {
                values.push_back(scalar_value(*it, *def));
            }
            if (def->type == coStrings)
                config.option<ConfigOptionStrings>(key, true)->values = std::move(values);
            else if (def->type == coString)
                config.option<ConfigOptionString>(key, true)->value = values.front();
            else {
                const char delimiter = def->type == coPointsGroups || def->type == coIntsGroups ? '#' : ',';
                std::string serialized = values.front();
                for (size_t i = 1; i < values.size(); ++i)
                    serialized += delimiter + values[i];
                config.set_deserialize_strict(key, serialized);
            }
        } catch (const std::exception &e) {
            throw std::runtime_error("Invalid setting " + key + " (" + e.what() + ")");
        }
    }
}

DynamicPrintConfig make_config(const Arguments &args, const Project &project, const PlateData *plate)
{
    auto config = DynamicPrintConfig::full_print_config();
    std::string printer = args.printer;
    if (printer.empty() && (!args.filament.empty() || !args.process.empty())) {
        // Check partial replacements against the machine that will actually
        // print the project, even when the caller did not reselect it.
        if (const auto *id = project.config.option<ConfigOptionString>("printer_settings_id"))
            printer = id->value;
    }
    config.apply(orca_engine::load_presets(args.profiles, printer, args.filament, args.process));

    // Retain embedded categories unless the caller selected their replacement.
    auto embedded = project.config;
    auto omit = [&](const std::vector<std::string> &keys, const char *id) {
        for (const auto &key : keys)
            embedded.erase(key);
        embedded.erase(id);
    };
    if (!args.printer.empty())
        omit(Preset::printer_options(), "printer_settings_id");
    if (!args.filament.empty()) {
        omit(Preset::filament_options(), "filament_settings_id");
        embedded.erase("filament_self_index");
        embedded.erase("filament_ids");
        // Preserve painted slot numbers when one material replaces all project filaments.
        if (const auto *slots = project.config.option<ConfigOptionFloats>("filament_diameter"); slots && !slots->empty()) {
            config.option<ConfigOptionFloats>("filament_diameter")->resize(slots->size());
            config.option<ConfigOptionStrings>("filament_settings_id", true)->resize(slots->size());
        }
    }
    if (!args.process.empty())
        omit(Preset::print_options(), "print_settings_id");
    config.apply(embedded);
    if (plate)
        config.apply(plate->config);
    for (const auto &key : config.keys())
        if (reserved_option(key))
            config.erase(key);
    config.option<ConfigOptionStrings>("post_process", true)->values.clear();
    config.opt_string("filename_format", true) = "result.gcode";
    config.set("has_filament_switcher", false, true);
    config.set("enable_filament_dynamic_map", false, true);
    apply_settings(config, args.settings);
    if (config.has("printer_technology") && config.opt_enum<PrinterTechnology>("printer_technology") != ptFFF)
        throw std::runtime_error("Only FFF printers are supported");

    const auto filaments = config.option<ConfigOptionFloats>("filament_diameter")->size();
    if (filaments == 0 || config.option<ConfigOptionFloats>("nozzle_diameter")->empty())
        throw std::runtime_error("At least one filament and nozzle are required");
    config.option<ConfigOptionInts>("filament_map", true)->values.resize(filaments, 1);
    config.normalize_fdm();
    auto &indices = config.option<ConfigOptionInts>("filament_self_index", true)->values;
    if (indices.size() < filaments) {
        indices.resize(filaments);
        std::iota(indices.begin(), indices.end(), 1);
    }
    ensure_filament_variant_columns(config, filaments);
    normalize_filament_values_to_variants(config);
    const auto errors = config.validate(true);
    if (!errors.empty())
        throw std::runtime_error(errors.begin()->first + " " + errors.begin()->second);
    return config;
}

Vec3d plate_origin(const Project &project, int index, const DynamicPrintConfig &config)
{
    if (index == 0)
        return Vec3d::Zero();
    const auto *area = project.config.option<ConfigOptionPoints>("printable_area");
    if (!area)
        area = config.option<ConfigOptionPoints>("printable_area");
    if (area->size() < 3)
        throw std::runtime_error("Invalid project bed shape");
    // Orca stores instances in a square grid with a 20% gap between plates.
    const int cols = static_cast<int>(std::ceil(std::sqrt(project.plates.size())));
    const Vec2d size = BoundingBoxf(area->values).size();
    return Vec3d((index % cols) * 1.2 * std::floor(size.x()), -(index / cols) * 1.2 * std::floor(size.y()), 0.);
}

void prepare_model(Model &model, const DynamicPrintConfig &config, const Vec3d &origin, size_t plate_count)
{
    auto bed = config.option<ConfigOptionPoints>("printable_area")->values;
    const double height = config.opt_float("printable_height");
    if (bed.size() < 3 || height <= 0 || Polygon::new_scale(bed).area() == 0.)
        throw std::runtime_error("Invalid printable area or height");
    if (plate_count == 0) {
        for (auto *object : model.objects)
            object->ensure_on_bed();
        if (model.objects.size() == 1 && model.objects.front()->instances.size() == 1) {
            // Use Orca's integer placement grid for raw meshes. Centering the
            // floating-point bounding box can change rounded G-code coordinates.
            ArrangePolygons items{get_instance_arrange_poly(model.objects.front()->instances.front(), config)};
            ArrangePolygons excluded;
            ArrangeParams params;
            params.progressind = nullptr;
            params.avoid_extrusion_cali_region = false;
            params.align_center = config.option<ConfigOptionPoint>("best_object_pos")->value;
            params.printable_height = height;
            params.min_obj_distance = 0;
            params.align_to_y_axis = config.opt_enum<PrinterStructure>("printer_structure") == PrinterStructure::psI3;
            arrangement::update_arrange_items(items, excluded, &config, params);
            arrangement::arrange(items, excluded, arrangement::get_shrink_bedpts(&config, params), params);
            if (items.front().bed_idx != 0)
                throw std::runtime_error("The object cannot be placed on the selected bed");
            items.front().apply();
        } else {
            model.center_instances_around_point(BoundingBoxf(bed).center());
        }
    }
    auto areas = config.option<ConfigOptionPointsGroups>("extruder_printable_area")->values;
    for (auto &point : bed)
        point += origin.head<2>();
    for (auto &area : areas)
        for (auto &point : area)
            point += origin.head<2>();
    BuildVolume volume(make_counter_clockwise(bed), height, areas,
                       config.option<ConfigOptionFloatsNullable>("extruder_printable_height")->values);
    if (!model.update_print_volume_state(volume))
        throw std::runtime_error("No object fits inside the selected print volume");
    for (const auto *object : model.objects)
        for (const auto *instance : object->instances) {
            if (object->printable && instance->printable && !instance->is_printable())
                throw std::runtime_error("An object is outside the selected print volume");
        }
}

void progress(int percent)
{
    std::fprintf(stderr, "{\"progress\":%d}\n", percent);
}

json run(const Arguments &args)
{
    Workspace workspace(args);
    fs::permissions(workspace.path, fs::owner_all);
    set_temporary_dir(workspace.path.string());
    set_data_dir(workspace.path.string());
    set_resources_dir(fs::absolute(args.profiles).parent_path().string());
    // The development profile enables verbose stdout logs. Reserve it for JSON.
    boost::log::core::get()->set_logging_enabled(false);
    progress(0);

    Project project;
    const auto strategy = LoadStrategy::LoadModel | LoadStrategy::LoadConfig | LoadStrategy::AddDefaultInstances;
    Model model = Model::read_from_file(args.input, &project.config, nullptr, strategy, &project.plates, &project.presets,
                                        nullptr, nullptr, nullptr, nullptr, nullptr, args.plate);
    // Workspace owns the import cache. Avoid scheduling a GUI backup cleanup
    // thread that would race the workspace destructor.
    model.set_backup_path("detach");
    const int index = args.plate - 1;
    if (index > 0 && static_cast<size_t>(index) >= project.plates.size())
        throw std::runtime_error("Selected plate does not exist");
    const PlateData *plate = project.plates.empty() ? nullptr : project.plates[index];
    model.curr_plate_index = index;
    const auto config = make_config(args, project, plate);
    const Vec3d origin = plate_origin(project, index, config);
    prepare_model(model, config, origin, project.plates.size());

    Print print;
    print.set_plate_index(index);
    print.set_plate_origin(origin);
    if (plate)
        print.set_plate_name(plate->plate_name);
    print.set_status_callback([last = 0](const PrintBase::SlicingStatus &status) mutable {
        if (status.percent > last && status.percent < 100)
            progress(last = status.percent);
    });
    print.apply(model, config);
    print.is_BBL_printer() = config.opt_string("printer_model").rfind("Bambu Lab", 0) == 0;
    print.set_check_multi_filaments_compatibility(true);
    const auto error = print.validate();
    if (!error.string.empty())
        throw std::runtime_error(error.string);
    if (print.empty())
        throw std::runtime_error("No printable objects on selected plate");

    json stats{{"plate", args.plate}, {"objects", print.num_object_instances()}};
    if (args.slice) {
        Model::setExtruderParams(config, config.option<ConfigOptionFloats>("filament_diameter")->size());
        Model::setPrintSpeedTable(config, print.config());
        print.process();
        if (const auto conflict = print.get_conflict_string(); !conflict.empty())
            throw std::runtime_error(conflict);
        GCodeProcessorResult result;
        const fs::path staged = workspace.path / "result.gcode";
        print.export_gcode(staged.string(), &result);
        if (result.toolpath_outside || result.gcode_check_result.error_code)
            throw std::runtime_error("Generated toolpath is outside the printable area");
        const auto &usage = print.print_statistics();
        stats["estimated_time_s"] = result.print_statistics.modes[static_cast<size_t>(PrintEstimatedStatistics::ETimeMode::Normal)].time;
        stats["filament_mm"] = usage.total_used_filament;
        stats["filament_g"] = usage.total_weight;
        stats["filament_cost"] = usage.total_cost;
        stats["gcode_bytes"] = fs::file_size(staged);
        fs::rename(staged, args.output);
    }
    progress(100);
    return stats;
}
} // namespace

int main(int argc, char **argv)
{
    json response;
    try {
        boost::nowide::args utf8_args(argc, argv);
        boost::nowide::nowide_filesystem();
        response = {{"ok", true}, {"stats", run(parse_arguments(argc, argv))}};
    } catch (const Slic3r::SlicingErrors &e) {
        response = {{"ok", false}, {"error", e.errors_.empty() ? e.what() : e.errors_.front().what()}};
    } catch (const std::exception &e) {
        response = {{"ok", false}, {"error", e.what()}};
    } catch (...) {
        response = {{"ok", false}, {"error", "Unknown slicing error"}};
    }
    std::cout << response.dump(-1, ' ', false, json::error_handler_t::replace) << std::endl;
    return response.at("ok").get<bool>() ? 0 : 1;
}

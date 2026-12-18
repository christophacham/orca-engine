cmake_minimum_required(VERSION 3.13)
project(libslic3r)

include(PrecompiledHeader)

if(NOT DEFINED ORCA_CHECK_GCODE_PLACEHOLDERS)
    set(ORCA_CHECK_GCODE_PLACEHOLDERS "0")
endif()

configure_file(${CMAKE_CURRENT_SOURCE_DIR}/libslic3r_version.h.in ${CMAKE_CURRENT_BINARY_DIR}/libslic3r_version.h @ONLY)

if (MINGW)
    add_compile_options(-Wa,-mbig-obj)
endif ()

option(BUILD_SHARED_LIBS "Build shared libs" OFF)
option(USE_SLIC3R_CONSOLE_LOG "Enable console logging in RelWithDebInfo builds" OFF)

# External libraries used by specific libslic3r sub-libraries.
if (SLIC3R_STATIC)
    set(CGAL_Boost_USE_STATIC_LIBS ON CACHE BOOL "" FORCE)
endif ()
set(CGAL_DO_NOT_WARN_ABOUT_CMAKE_BUILD_TYPE ON CACHE BOOL "" FORCE)

cmake_policy(PUSH)
cmake_policy(SET CMP0011 NEW)
# CGAL's config resets policies (cmake_minimum_required ...3.31), so a plain SET
# can't reach it; the default opts its Boost lookup into BoostConfig (CMP0167).
set(CMAKE_POLICY_DEFAULT_CMP0167 NEW)
find_package(CGAL 6.2 REQUIRED)
unset(CMAKE_POLICY_DEFAULT_CMP0167)
cmake_policy(POP)

# Reset compile options of CGAL::CGAL. Despite it being linked privately, CGAL options
# (-frounding-math) still propagate to dependent libs which is not desired. Keep
# -frounding-math isolated to libslic3r_cgal.
get_target_property(_cgal_tgt CGAL::CGAL ALIASED_TARGET)
if (NOT TARGET ${_cgal_tgt})
    set(_cgal_tgt CGAL::CGAL)
endif ()
set(_cgal_rounding_opts "")
get_target_property(_opts ${_cgal_tgt} INTERFACE_COMPILE_OPTIONS)
if (_opts)
    set(_opts_bad "${_opts}")
    set(_opts_good "${_opts}")
    list(FILTER _opts_bad INCLUDE REGEX frounding-math)
    list(FILTER _opts_good EXCLUDE REGEX frounding-math)
    set_target_properties(${_cgal_tgt} PROPERTIES INTERFACE_COMPILE_OPTIONS "${_opts_good}")
    set(_cgal_rounding_opts "${_opts_bad}")
endif ()

# Find the OCCT and related libraries (isolated strictly to slic3r_format_step).
set(OpenCASCADE_DIR "${CMAKE_PREFIX_PATH}/lib/cmake/occt")
find_package(OpenCASCADE REQUIRED)

find_package(JPEG REQUIRED)

if (APPLE)
    find_library(FOUNDATION Foundation REQUIRED)
endif ()

# deps/OCCT/OCCT.cmake builds exactly these toolkits; keep its _occt_toolkits list in step.
set(OCCT_LIBS
    TKDESTEP
    TKDE
    TKXCAF
    TKXSBase
    TKVCAF
    TKCAF
    TKLCAF
    TKCDF
    TKV3d
    TKService
    TKMesh
    TKBO
    TKPrim
    TKHLR
    TKShHealing
    TKTopAlgo
    TKGeomAlgo
    TKBRep
    TKGeomBase
    TKG3d
    TKG2d
    TKMath
    TKernel
)
# Published for the Windows packaging step in the top-level CMakeLists.txt.
set(OCCT_LIBS "${OCCT_LIBS}" CACHE INTERNAL "OCCT toolkits linked by libslic3r")
# OCCT built with BUILD_USE_PCH exports the precompiled headers of TKernel, TKMath, TKBRep
# and TKBool to consumers, so CMake would merge them into libslic3r's own precompiled header
# (pulling <windows.h> into every libslic3r source on Windows). They only speed up OCCT's
# own build; keep them out of ours. OpenCASCADE_LIBRARIES lists every installed toolkit, so
# this also covers toolkits reached only through another toolkit's link interface.
foreach (_occt_lib IN LISTS OpenCASCADE_LIBRARIES OCCT_LIBS)
    if (TARGET ${_occt_lib})
        set_property(TARGET ${_occt_lib} PROPERTY INTERFACE_PRECOMPILE_HEADERS "")
    endif ()
endforeach ()
if (WIN32)
    # OCCT installs RelWithDebInfo and Debug builds to bin/occti and bin/occtd, so each build
    # type's DLL directory is read from the imported target, falling back to the first installed
    # build, as CMake does when linking.
    get_target_property(_occt_configs TKernel IMPORTED_CONFIGURATIONS)
    list(GET _occt_configs 0 _occt_fallback)
    foreach (_build_config IN ITEMS DEBUG RELEASE RELWITHDEBINFO MINSIZEREL)
        set(_occt_config ${_occt_fallback})
        if (_build_config IN_LIST _occt_configs)
            set(_occt_config ${_build_config})
        endif ()
        get_target_property(_occt_dll TKernel IMPORTED_LOCATION_${_occt_config})
        get_filename_component(_occt_bin "${_occt_dll}" DIRECTORY)
        set(OCCT_BIN_DIR_${_build_config} "${_occt_bin}" CACHE INTERNAL "OCCT DLL directory for ${_build_config} builds")
    endforeach ()
endif ()

# ---------------------------------------------------------------------------
# Modular acyclic static sub-libraries of libslic3r (topological order).
# ---------------------------------------------------------------------------

# 1. slic3r_core: foundational utilities, threading, serialization, versioning, compression.
set(slic3r_core_sources
    AnyPtr.hpp
    BlacklistedLibraryCheck.cpp
    BlacklistedLibraryCheck.hpp
    Color.cpp
    Color.hpp
    CommonDefs.hpp
    enum_bitmask.hpp
    Execution/Execution.hpp
    Execution/ExecutionSeq.hpp
    Execution/ExecutionTBB.hpp
    FileParserError.hpp
    format.hpp
    InstanceLock.cpp
    InstanceLock.hpp
    Int128.hpp
    libslic3r.cpp
    libslic3r.h
    LocalesUtils.cpp
    LocalesUtils.hpp
    MD5.cpp
    MD5.hpp
    miniz_extension.cpp
    miniz_extension.hpp
    MTUtils.hpp
    MutablePriorityQueue.hpp
    ObjectID.cpp
    ObjectID.hpp
    ParallelForFirstError.hpp
    ParallelResolve.hpp
    pchheader.cpp
    pchheader.hpp
    Platform.cpp
    Platform.hpp
    PNGReadWrite.cpp
    PNGReadWrite.hpp
    Semver.cpp
    SourceDateEpoch.cpp
    SourceDateEpoch.hpp
    Technologies.hpp
    Thread.cpp
    Thread.hpp
    ThumbnailData.cpp
    ThumbnailData.hpp
    Time.cpp
    Time.hpp
    Timer.cpp
    Timer.hpp
    utils.cpp
    Utils.hpp
    Zipper.cpp
    Zipper.hpp
)
if (APPLE)
    list(APPEND slic3r_core_sources MacUtils.mm)
endif ()
add_library(slic3r_core STATIC
    ${slic3r_core_sources}
    "${CMAKE_CURRENT_BINARY_DIR}/libslic3r_version.h"
)
target_include_directories(slic3r_core PUBLIC ${CMAKE_CURRENT_BINARY_DIR})
target_include_directories(slic3r_core SYSTEM PUBLIC ${CMAKE_SOURCE_DIR}/deps_src)
target_compile_definitions(slic3r_core PUBLIC -DUSE_TBB -DTBB_USE_CAPTURED_EXCEPTION=0)
# CGAL changes Kd_tree's member layout when TBB is enabled. Match libslic3r_cgal
# in every consumer so inline constructors/destructors cannot mix the two layouts.
target_compile_definitions(slic3r_core PUBLIC CGAL_LINKED_WITH_TBB)
if (USE_SLIC3R_CONSOLE_LOG)
    target_compile_definitions(slic3r_core PUBLIC $<$<CONFIG:RelWithDebInfo>:SLIC3R_CONSOLE_LOG>)
endif ()
if (WIN32)
    # Public, since BlacklistedLibraryCheck.hpp includes windows.h. Empty
    # WIN32_LEAN_AND_MEAN matches the sources that define it themselves.
    target_compile_definitions(slic3r_core PUBLIC "WIN32_LEAN_AND_MEAN=" "NOMINMAX")
endif ()
target_link_libraries(slic3r_core
    PUBLIC
        Eigen3::Eigen
        miniz
        boost_libs
        TBB::tbb
        cereal::cereal
        semver
    PRIVATE
        PNG::PNG
        ZLIB::ZLIB
        TBB::tbbmalloc
        ${CMAKE_DL_LIBS}
)
if (APPLE)
    target_link_libraries(slic3r_core PRIVATE ${FOUNDATION})
endif ()
if (WIN32)
    target_link_libraries(slic3r_core PRIVATE Psapi.lib bcrypt.lib)
endif ()
if (SLIC3R_PROFILE)
    target_link_libraries(slic3r_core PUBLIC Shiny)
endif ()

# 2. slic3r_geometry: 2D geometry, Clipper2 wrappers, Voronoi, medial axis, arcs, spatial trees.
set(slic3r_geometry_sources
    AABBTreeIndirect.hpp
    AABBTreeLines.hpp
    Algorithm/LineSplit.cpp
    Algorithm/LineSplit.hpp
    Algorithm/RegionExpansion.cpp
    Algorithm/RegionExpansion.hpp
    ArcFitter.cpp
    ArcFitter.hpp
    BoostPolygonTraits.hpp
    BoundingBox.cpp
    BoundingBox.hpp
    Circle.cpp
    Circle.hpp
    ClipperUtils.cpp
    ClipperUtils.hpp
    ClipperZUtils.cpp
    ClipperZUtils.hpp
    CurveModel.cpp
    CurveModel.hpp
    EdgeGrid.cpp
    EdgeGrid.hpp
    ExPolygon.cpp
    ExPolygon.hpp
    ExPolygonsIndex.cpp
    ExPolygonsIndex.hpp
    Geometry.cpp
    Geometry.hpp
    Geometry/ArcWelder.cpp
    Geometry/ArcWelder.hpp
    Geometry/Bicubic.hpp
    Geometry/Circle.cpp
    Geometry/Circle.hpp
    Geometry/ColoredLine.hpp
    Geometry/ConvexHull.cpp
    Geometry/ConvexHull.hpp
    Geometry/Curves.hpp
    Geometry/MedialAxis.cpp
    Geometry/MedialAxis.hpp
    Geometry/PchipInterpolatorHelper.cpp
    Geometry/PchipInterpolatorHelper.hpp
    Geometry/PolygonsPointIndex.hpp
    Geometry/PolygonsSegmentIndex.hpp
    Geometry/Voronoi.cpp
    Geometry/Voronoi.hpp
    Geometry/VoronoiOffset.cpp
    Geometry/VoronoiOffset.hpp
    Geometry/VoronoiUtils.cpp
    Geometry/VoronoiUtils.hpp
    Geometry/VoronoiUtilsCgal.cpp
    Geometry/VoronoiUtilsCgal.hpp
    Geometry/VoronoiVisualUtils.hpp
    KDTreeIndirect.hpp
    Line.cpp
    Line.hpp
    MarchingSquares.hpp
    MinAreaBoundingBox.cpp
    MinAreaBoundingBox.hpp
    MinimumSpanningTree.cpp
    MinimumSpanningTree.hpp
    MultiPoint.cpp
    MultiPoint.hpp
    MutablePolygon.cpp
    MutablePolygon.hpp
    Optimize/BruteforceOptimizer.hpp
    Optimize/NLoptOptimizer.hpp
    Optimize/Optimizer.hpp
    Point.cpp
    Point.hpp
    Polygon.cpp
    Polygon.hpp
    PolygonTrimmer.cpp
    PolygonTrimmer.hpp
    Polyline.cpp
    Polyline.hpp
    PrincipalComponents2D.cpp
    PrincipalComponents2D.hpp
    ShortestPath2D.cpp
    ShortestPath2D.hpp
    SVG.cpp
    SVG.hpp
)
add_library(slic3r_geometry STATIC ${slic3r_geometry_sources})
target_link_libraries(slic3r_geometry
    PUBLIC
        slic3r_core
        Clipper2
    PRIVATE
        ${_cgal_tgt}
        libnest2d_headers
        PNG::PNG
)
if (MSVC AND "${CMAKE_SIZEOF_VOID_P}" STREQUAL "4") # 32 bit MSVC workaround
    target_compile_definitions(slic3r_geometry PRIVATE CGAL_DO_NOT_USE_MPZF)
endif ()

# 2b. libslic3r_cgal: isolated CGAL kernels compiled with -frounding-math.
add_library(libslic3r_cgal STATIC
    IntersectionPoints.hpp IntersectionPoints.cpp
    Triangulation.hpp Triangulation.cpp
)
target_include_directories(libslic3r_cgal PRIVATE ${CMAKE_CURRENT_BINARY_DIR})
if (_cgal_rounding_opts)
    target_compile_options(libslic3r_cgal PRIVATE "${_cgal_rounding_opts}")
endif ()
if (IS_CLANG_CL)
    # CGAL passes /fp:strict /fp:except-. clang-cl reports the second as overriding part of
    # the first; the settings cc1 receives are the same ones MSVC produces from that pair.
    target_compile_options(libslic3r_cgal PRIVATE -Wno-overriding-option)
endif ()
# Lets CGAL algorithms given CGAL::Parallel_if_available_tag run on TBB.
target_compile_definitions(libslic3r_cgal PRIVATE CGAL_LINKED_WITH_TBB)
target_link_libraries(libslic3r_cgal PRIVATE ${_cgal_tgt} slic3r_geometry admesh boost_libs TBB::tbb)
if (MSVC AND "${CMAKE_SIZEOF_VOID_P}" STREQUAL "4") # 32 bit MSVC workaround
    target_compile_definitions(libslic3r_cgal PRIVATE CGAL_DO_NOT_USE_MPZF)
endif ()

# 3. slic3r_extrusion: extrusion entities, flows, surfaces, path ordering.
set(slic3r_extrusion_sources
    Extruder.cpp
    Extruder.hpp
    ExtrusionEntity.cpp
    ExtrusionEntity.hpp
    ExtrusionEntityCollection.cpp
    ExtrusionEntityCollection.hpp
    ExtrusionProcessor.hpp
    ExtrusionSimulator.cpp
    ExtrusionSimulator.hpp
    Flow.cpp
    Flow.hpp
    ShortestPath.cpp
    ShortestPath.hpp
    ShortestPathInternal.hpp
    Surface.cpp
    Surface.hpp
    SurfaceCollection.cpp
    SurfaceCollection.hpp
)
add_library(slic3r_extrusion STATIC ${slic3r_extrusion_sources})
target_link_libraries(slic3r_extrusion
    PUBLIC
        slic3r_core
        slic3r_geometry
)

# 4. slic3r_mesh: triangle meshes, slicing meshes, tessellation, selection, simplification.
set(slic3r_mesh_sources
    ConnectedBodies.cpp
    ConnectedBodies.hpp
    FaceDetector.cpp
    FaceDetector.hpp
    IndexedMesh.cpp
    IndexedMesh.hpp
    MeshSplitImpl.hpp
    NormalUtils.cpp
    NormalUtils.hpp
    ShortEdgeCollapse.cpp
    ShortEdgeCollapse.hpp
    SlicesToTriangleMesh.cpp
    SlicesToTriangleMesh.hpp
    SurfaceMesh.hpp
    Tesselate.cpp
    Tesselate.hpp
    TriangleMesh.cpp
    TriangleMesh.hpp
    TriangleMeshSlicer.cpp
    TriangleMeshSlicer.hpp
    TriangleSelector.cpp
    TriangleSelector.hpp
    TriangleSetSampling.cpp
    TriangleSetSampling.hpp
    TriangulateWall.cpp
    TriangulateWall.hpp
)
add_library(slic3r_mesh STATIC ${slic3r_mesh_sources})
target_link_libraries(slic3r_mesh
    PUBLIC
        slic3r_core
        slic3r_geometry
        admesh
    PRIVATE
        qhull
        glu-libtess
        libnest2d_headers
)

# 5. slic3r_config: config storage, PrintConfig schema, placeholders, filament/material models.
set(slic3r_config_sources
    CalibTypes.hpp
    ColorDecomposeRecipe.cpp
    ColorDecomposeRecipe.hpp
    Config.cpp
    Config.hpp
    FilamentMixer.cpp
    FilamentMixer.hpp
    FilamentMixerModel.hpp
    FuzzySkinConfig.hpp
    MaterialType.cpp
    MaterialType.hpp
    MultiNozzleUtils.cpp
    MultiNozzleUtils.hpp
    ParameterUtils.cpp
    ParameterUtils.hpp
    PlaceholderParser.cpp
    PlaceholderParser.hpp
    PrintConfig.cpp
    PrintConfig.hpp
    ThumbnailConfig.cpp
    ThumbnailConfig.hpp
)
add_library(slic3r_config STATIC ${slic3r_config_sources})
target_link_libraries(slic3r_config
    PUBLIC
        slic3r_core
        slic3r_geometry
        slic3r_extrusion
)

# 6. slic3r_presets: presets, PresetBundle, AppConfig, ProfileLibrary, filament groups, flushing.
set(slic3r_presets_sources
    AppConfig.cpp
    AppConfig.hpp
    FilamentGroup.cpp
    FilamentGroup.hpp
    FilamentGroupUtils.cpp
    FilamentGroupUtils.hpp
    FilamentTempType.cpp
    FilamentTempType.hpp
    FlushVolCalc.cpp
    FlushVolCalc.hpp
    FlushVolPredictor.cpp
    FlushVolPredictor.hpp
    Preset.cpp
    Preset.hpp
    PresetBundle.cpp
    PresetBundle.hpp
    PresetCacheFormat.cpp
    PresetCacheFormat.hpp
    PresetVendorInstall.cpp
    PrinterAssetRef.hpp
    PrinterBedAssets.hpp
    ProfileLibrary.cpp
    ProfileLibrary.hpp
    PublishSelection.cpp
    PublishSelection.hpp
    PublishSettings.cpp
    PublishSettings.hpp
    ToolOrderUtils.cpp
    ToolOrderUtils.hpp
)
add_library(slic3r_presets STATIC ${slic3r_presets_sources})
target_link_libraries(slic3r_presets
    PUBLIC
        slic3r_core
        slic3r_config
)

# 7. slic3r_model: Model data structures, BuildVolume, IMEX zones/helpers, ProjectTask.
set(slic3r_model_sources
    BuildVolume.cpp
    BuildVolume.hpp
    IMEXHelpers.cpp
    IMEXHelpers.hpp
    IMEXZones.cpp
    IMEXZones.hpp
    Model.cpp
    Model.hpp
    ProjectTask.cpp
    ProjectTask.hpp
)
add_library(slic3r_model STATIC ${slic3r_model_sources})
target_link_libraries(slic3r_model
    PUBLIC
        slic3r_core
        slic3r_geometry
        slic3r_mesh
        slic3r_config
)

# 8. slic3r_arrange: 2D bed arrangement via libnest2d.
set(slic3r_arrange_sources
    Arrange.cpp
    Arrange.hpp
    IMEXArrange.cpp
    IMEXArrange.hpp
    ModelArrange.cpp
    ModelArrange.hpp
)
add_library(slic3r_arrange STATIC ${slic3r_arrange_sources})
target_link_libraries(slic3r_arrange
    PUBLIC
        slic3r_core
        slic3r_geometry
        slic3r_config
        slic3r_presets
        slic3r_model
        libnest2d
)

# 9. slic3r_format_mesh: STL, OBJ, AMF importers/exporters.
set(slic3r_format_mesh_sources
    Format/AMF.cpp
    Format/AMF.hpp
    Format/OBJ.cpp
    Format/OBJ.hpp
    Format/objparser.cpp
    Format/objparser.hpp
    Format/STL.cpp
    Format/STL.hpp
)
add_library(slic3r_format_mesh STATIC ${slic3r_format_mesh_sources})
target_include_directories(slic3r_format_mesh SYSTEM PRIVATE ${EXPAT_INCLUDE_DIRS})
if (WIN32)
    # Expat is linked statically; upstream headers declare the API __declspec(dllimport)
    # unless XML_STATIC is defined.
    target_compile_definitions(slic3r_format_mesh PRIVATE XML_STATIC)
endif ()
target_link_libraries(slic3r_format_mesh
    PUBLIC
        slic3r_core
        slic3r_geometry
        slic3r_mesh
        slic3r_model
    PRIVATE
        ${EXPAT_LIBRARIES}
)

# 10. slic3r_format_3mf: standard 3MF and Bambu/Orca BBS 3MF importers/exporters.
set(slic3r_format_3mf_sources
    Format/3mf.cpp
    Format/3mf.hpp
    Format/AssembleList.cpp
    Format/AssembleList.hpp
    Format/bbs_3mf.cpp
    Format/bbs_3mf.hpp
    Format/ImportNames.cpp
    Format/ImportNames.hpp
    Format/ProjectStrategy.hpp
)
add_library(slic3r_format_3mf STATIC ${slic3r_format_3mf_sources})
target_include_directories(slic3r_format_3mf SYSTEM PUBLIC ${EXPAT_INCLUDE_DIRS})
if (WIN32)
    # Format/3mf.hpp includes <expat.h>.
    target_compile_definitions(slic3r_format_3mf PUBLIC XML_STATIC)
endif ()
target_link_libraries(slic3r_format_3mf
    PUBLIC
        slic3r_core
        slic3r_geometry
        slic3r_mesh
        slic3r_config
        slic3r_presets
        slic3r_model
    PRIVATE
        ${EXPAT_LIBRARIES}
)

# 11. slic3r_format_step: STEP importer (sole OpenCASCADE consumer in libslic3r).
set(slic3r_format_step_sources
    Format/STEP.cpp
    Format/STEP.hpp
)
add_library(slic3r_format_step STATIC ${slic3r_format_step_sources})
target_include_directories(slic3r_format_step SYSTEM PUBLIC ${OpenCASCADE_INCLUDE_DIR})
target_link_libraries(slic3r_format_step
    PUBLIC
        slic3r_core
        slic3r_mesh
        slic3r_config
        slic3r_model
        ${OCCT_LIBS}
)

# 12. slic3r_fff_data: Print/PrintObject/Layer data structures, slicing geometry, belt transforms.
set(slic3r_fff_data_sources
    BeltSliceStrategy.cpp
    BeltSliceStrategy.hpp
    BeltTransform.cpp
    BeltTransform.hpp
    ContourZ.cpp
    ExclusionVolumeGeometry.cpp
    ExclusionVolumeGeometry.hpp
    Layer.cpp
    Layer.hpp
    LayerRegion.cpp
    MachineFrameTransform.cpp
    MachineFrameTransform.hpp
    MultiMaterialSegmentation.cpp
    MultiMaterialSegmentation.hpp
    Print.cpp
    Print.hpp
    PrintApply.cpp
    PrintBase.cpp
    PrintBase.hpp
    PrintObject.cpp
    PrintRegion.cpp
    Slicing.cpp
    Slicing.hpp
    SlicingAdaptive.cpp
    SlicingAdaptive.hpp
)
add_library(slic3r_fff_data STATIC ${slic3r_fff_data_sources})
target_link_libraries(slic3r_fff_data
    PUBLIC
        slic3r_core
        slic3r_geometry
        slic3r_extrusion
        slic3r_mesh
        slic3r_config
        slic3r_presets
        slic3r_model
)

# 13. slic3r_perimeters: Arachne wall generator, classic perimeters, bridges, fuzzy skin.
set(slic3r_perimeters_sources
    Arachne/BeadingStrategy/BeadingStrategy.cpp
    Arachne/BeadingStrategy/BeadingStrategy.hpp
    Arachne/BeadingStrategy/BeadingStrategyFactory.cpp
    Arachne/BeadingStrategy/BeadingStrategyFactory.hpp
    Arachne/BeadingStrategy/DistributedBeadingStrategy.cpp
    Arachne/BeadingStrategy/DistributedBeadingStrategy.hpp
    Arachne/BeadingStrategy/LimitedBeadingStrategy.cpp
    Arachne/BeadingStrategy/LimitedBeadingStrategy.hpp
    Arachne/BeadingStrategy/OuterWallInsetBeadingStrategy.cpp
    Arachne/BeadingStrategy/OuterWallInsetBeadingStrategy.hpp
    Arachne/BeadingStrategy/RedistributeBeadingStrategy.cpp
    Arachne/BeadingStrategy/RedistributeBeadingStrategy.hpp
    Arachne/BeadingStrategy/WideningBeadingStrategy.cpp
    Arachne/BeadingStrategy/WideningBeadingStrategy.hpp
    Arachne/SkeletalTrapezoidation.cpp
    Arachne/SkeletalTrapezoidation.hpp
    Arachne/SkeletalTrapezoidationEdge.hpp
    Arachne/SkeletalTrapezoidationGraph.cpp
    Arachne/SkeletalTrapezoidationGraph.hpp
    Arachne/SkeletalTrapezoidationJoint.hpp
    Arachne/utils/ExtrusionJunction.hpp
    Arachne/utils/ExtrusionLine.cpp
    Arachne/utils/ExtrusionLine.hpp
    Arachne/utils/HalfEdge.hpp
    Arachne/utils/HalfEdgeGraph.hpp
    Arachne/utils/HalfEdgeNode.hpp
    Arachne/utils/PolygonsPointIndex.hpp
    Arachne/utils/PolygonsSegmentIndex.hpp
    Arachne/utils/PolylineStitcher.cpp
    Arachne/utils/PolylineStitcher.hpp
    Arachne/utils/SparseGrid.hpp
    Arachne/utils/SparseLineGrid.hpp
    Arachne/utils/SparsePointGrid.hpp
    Arachne/utils/SquareGrid.cpp
    Arachne/utils/SquareGrid.hpp
    Arachne/WallToolPaths.cpp
    Arachne/WallToolPaths.hpp
    BridgeDetector.cpp
    BridgeDetector.hpp
    ElephantFootCompensation.cpp
    ElephantFootCompensation.hpp
    Feature/FuzzySkin/FuzzySkin.cpp
    Feature/FuzzySkin/FuzzySkin.hpp
    LayerPerimeters.cpp
    PerimeterGenerator.cpp
    PerimeterGenerator.hpp
    VariableWidth.cpp
    VariableWidth.hpp
)
add_library(slic3r_perimeters STATIC ${slic3r_perimeters_sources})
target_link_libraries(slic3r_perimeters
    PUBLIC
        slic3r_core
        slic3r_geometry
        slic3r_extrusion
        slic3r_config
        slic3r_fff_data
    PRIVATE
        noise::noise
)

# 14. slic3r_fill: infill patterns, lightning infill, interlocking voxel fill.
set(slic3r_fill_sources
    Feature/Interlocking/InterlockingGenerator.cpp
    Feature/Interlocking/InterlockingGenerator.hpp
    Feature/Interlocking/VoxelUtils.cpp
    Feature/Interlocking/VoxelUtils.hpp
    Fill/AdaptiveInfillField.cpp
    Fill/AdaptiveInfillField.hpp
    Fill/Fill.cpp
    Fill/Fill.hpp
    Fill/Fill3DHoneycomb.cpp
    Fill/Fill3DHoneycomb.hpp
    Fill/FillAdaptive.cpp
    Fill/FillAdaptive.hpp
    Fill/FillBase.cpp
    Fill/FillBase.hpp
    Fill/FillConcentric.cpp
    Fill/FillConcentric.hpp
    Fill/FillConcentricInternal.cpp
    Fill/FillConcentricInternal.hpp
    Fill/FillCornerSmoothing.cpp
    Fill/FillCornerSmoothing.hpp
    Fill/FillCrossHatch.cpp
    Fill/FillCrossHatch.hpp
    Fill/FillGyroid.cpp
    Fill/FillGyroid.hpp
    Fill/FillHoneycomb.cpp
    Fill/FillHoneycomb.hpp
    Fill/FillLightning.cpp
    Fill/FillLightning.hpp
    Fill/FillLine.cpp
    Fill/FillLine.hpp
    Fill/FillPlanePath.cpp
    Fill/FillPlanePath.hpp
    Fill/FillRectilinear.cpp
    Fill/FillRectilinear.hpp
    Fill/FillSpiralInset.cpp
    Fill/FillSpiralInset.hpp
    Fill/FillTpmsD.cpp
    Fill/FillTpmsD.hpp
    Fill/FillTpmsFK.cpp
    Fill/FillTpmsFK.hpp
    Fill/Lightning/DistanceField.cpp
    Fill/Lightning/DistanceField.hpp
    Fill/Lightning/Generator.cpp
    Fill/Lightning/Generator.hpp
    Fill/Lightning/Layer.cpp
    Fill/Lightning/Layer.hpp
    Fill/Lightning/TreeNode.cpp
    Fill/Lightning/TreeNode.hpp
)
add_library(slic3r_fill STATIC ${slic3r_fill_sources})
target_link_libraries(slic3r_fill
    PUBLIC
        slic3r_core
        slic3r_geometry
        slic3r_extrusion
        slic3r_config
        slic3r_fff_data
        slic3r_perimeters
)

# 15. slic3r_support: normal and tree supports, support spot detection.
set(slic3r_support_sources
    Support/BeltFloorContext.cpp
    Support/BeltFloorContext.hpp
    Support/SupportCommon.cpp
    Support/SupportCommon.hpp
    Support/SupportLayer.hpp
    Support/SupportMaterial.cpp
    Support/SupportMaterial.hpp
    Support/SupportParameters.hpp
    Support/SupportSpotsGenerator.cpp
    Support/SupportSpotsGenerator.hpp
    Support/TreeModelVolumes.cpp
    Support/TreeModelVolumes.hpp
    Support/TreeSupport.cpp
    Support/TreeSupport.hpp
    Support/TreeSupport3D.cpp
    Support/TreeSupport3D.hpp
    Support/TreeSupportCommon.hpp
)
add_library(slic3r_support STATIC ${slic3r_support_sources})
target_link_libraries(slic3r_support
    PUBLIC
        slic3r_core
        slic3r_geometry
        slic3r_extrusion
        slic3r_mesh
        slic3r_config
        slic3r_model
        slic3r_fff_data
        slic3r_fill
    PRIVATE
        libnest2d_headers
)

# 16. slic3r_gcode: G-code generation, kinematics, wipe tower, seams, thumbnails, GCodeProcessor.
set(slic3r_gcode_sources
    BeltGCode.cpp
    BeltGCode.hpp
    BeltPurge.cpp
    calib.cpp
    calib.hpp
    CustomGCode.cpp
    CustomGCode.hpp
    GCode.cpp
    GCode.hpp
    GCode/AdaptivePAInterpolator.cpp
    GCode/AdaptivePAInterpolator.hpp
    GCode/AdaptivePAProcessor.cpp
    GCode/AdaptivePAProcessor.hpp
    GCode/AvoidCrossingPerimeters.cpp
    GCode/AvoidCrossingPerimeters.hpp
    GCode/BeltBackTransform.cpp
    GCode/BeltBackTransform.hpp
    GCode/BeltKinematics.cpp
    GCode/BeltKinematics.hpp
    GCode/ConflictChecker.cpp
    GCode/ConflictChecker.hpp
    GCode/CoolingBuffer.cpp
    GCode/CoolingBuffer.hpp
    GCode/ElegooGCodeProcessorHelper.cpp
    GCode/ExclusionVolumePathCheck.cpp
    GCode/ExclusionVolumePathCheck.hpp
    GCode/ExclusionVolumeTravelAvoidance.cpp
    GCode/ExclusionVolumeTravelAvoidance.hpp
    GCode/ExtrusionProcessor.hpp
    GCode/FanMover.cpp
    GCode/FanMover.hpp
    GCode/GCodeProcessor.cpp
    GCode/GCodeProcessor.hpp
    GCode/GCodeStatistics.cpp
    GCode/GCodeStatistics.hpp
    GCode/MachineFrameTransform.hpp
    GCode/MachineKinematics.cpp
    GCode/MachineKinematics.hpp
    GCode/OrderingStrategies.cpp
    GCode/OrderingStrategies.hpp
    GCode/PchipInterpolatorHelper.hpp
    GCode/PreciseSeam.cpp
    GCode/PreciseSeam.hpp
    GCode/PreciseSeamInternal.hpp
    GCode/PressureEqualizer.cpp
    GCode/PressureEqualizer.hpp
    GCode/PrintExtents.cpp
    GCode/PrintExtents.hpp
    GCode/PrintWipeTower.cpp
    GCode/RetractWhenCrossingPerimeters.cpp
    GCode/RetractWhenCrossingPerimeters.hpp
    GCode/SeamContour.cpp
    GCode/SeamContour.hpp
    GCode/SeamPlacer.cpp
    GCode/SeamPlacer.hpp
    GCode/SmallAreaInfillFlowCompensationModel.cpp
    GCode/SmallAreaInfillFlowCompensationModel.hpp
    GCode/SmallAreaInfillFlowCompensator.cpp
    GCode/SmallAreaInfillFlowCompensator.hpp
    GCode/SpiralVase.cpp
    GCode/SpiralVase.hpp
    GCode/ThumbnailData.hpp
    GCode/Thumbnails.cpp
    GCode/Thumbnails.hpp
    GCode/TimelapsePosPicker.cpp
    GCode/TimelapsePosPicker.hpp
    GCode/ToolOrdering.cpp
    GCode/ToolOrdering.hpp
    GCode/ToolOrderUtils.hpp
    GCode/WipePathHelpers.cpp
    GCode/WipePathHelpers.hpp
    GCode/WipeTower.cpp
    GCode/WipeTower.hpp
    GCode/WipeTower2.cpp
    GCode/WipeTower2.hpp
    GCode/WipeTowerEstimate.cpp
    GCode/WipeTowerEstimate.hpp
    GCodeReader.cpp
    GCodeReader.hpp
    GCodeWriter.cpp
    GCodeWriter.hpp
)
add_library(slic3r_gcode STATIC ${slic3r_gcode_sources})
target_link_libraries(slic3r_gcode
    PUBLIC
        slic3r_core
        slic3r_geometry
        slic3r_extrusion
        slic3r_mesh
        slic3r_config
        slic3r_presets
        slic3r_model
        slic3r_fff_data
        slic3r_perimeters
        slic3r_fill
    PRIVATE
        libslic3r_cgal
        JPEG::JPEG
        qoi
)

# 17. slic3r_model_io: Model::read_from_file / write_to_file / backup facade over Format/*.
set(slic3r_model_io_sources
    ModelIO.cpp
)
add_library(slic3r_model_io STATIC ${slic3r_model_io_sources})
target_link_libraries(slic3r_model_io
    PUBLIC
        slic3r_core
        slic3r_config
        slic3r_model
        slic3r_format_mesh
        slic3r_format_3mf
        slic3r_gcode
)

# 18. slic3r_pipeline: top-level FFF slicing pipeline orchestration, brim, belt brim.
set(slic3r_pipeline_sources
    BeltBrim.cpp
    BeltBrim.hpp
    Brim.cpp
    Brim.hpp
    BrimEarsPoint.hpp
    PrintObjectPipeline.cpp
    PrintObjectSlice.cpp
    PrintPipeline.cpp
)
add_library(slic3r_pipeline STATIC ${slic3r_pipeline_sources})
target_link_libraries(slic3r_pipeline
    PUBLIC
        slic3r_core
        slic3r_geometry
        slic3r_extrusion
        slic3r_mesh
        slic3r_config
        slic3r_presets
        slic3r_model
        slic3r_fff_data
        slic3r_perimeters
        slic3r_fill
        slic3r_support
        slic3r_gcode
)

# Common per-target include directories, encoding checks, and IDE source groups.
set(_slic3r_all_sublibs
    slic3r_core
    slic3r_geometry
    slic3r_extrusion
    slic3r_mesh
    slic3r_config
    slic3r_presets
    slic3r_model
    slic3r_arrange
    slic3r_format_mesh
    slic3r_format_3mf
    slic3r_format_step
    slic3r_fff_data
    slic3r_perimeters
    slic3r_fill
    slic3r_support
    slic3r_gcode
    slic3r_model_io
    slic3r_pipeline
)

foreach (_tgt IN LISTS _slic3r_all_sublibs)
    target_include_directories(${_tgt} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
    # Expose Clipper2/admesh headers needed by pchheader.hpp without adding link edges
    # to lower layers.
    target_include_directories(${_tgt} SYSTEM PRIVATE
        $<TARGET_PROPERTY:Clipper2,INTERFACE_INCLUDE_DIRECTORIES>
        $<TARGET_PROPERTY:admesh,INTERFACE_INCLUDE_DIRECTORIES>
    )
    encoding_check(${_tgt})
    source_group(TREE ${CMAKE_CURRENT_SOURCE_DIR} FILES ${${_tgt}_sources})
endforeach ()

# Build a single precompiled header in slic3r_core and reuse it across every sub-library
# whose compile definitions match slic3r_core identically. Sub-libraries that pull in extra
# compile definitions (CGAL_USE_GMPXX, LIBNEST2D_*, XML_STATIC, OCC_CONVERT_SIGNALS) skip
# PCH so the compiler never triggers -Winvalid-pch or duplicates the ~1 GB .gch artifact.
if (SLIC3R_PCH AND NOT SLIC3R_SYNTAXONLY)
    add_precompiled_header(slic3r_core pchheader.hpp FORCEINCLUDE)
    if (NOT CMAKE_VERSION VERSION_LESS 3.16)
        foreach (_tgt IN ITEMS
            slic3r_extrusion
            slic3r_config
            slic3r_presets
            slic3r_model
            slic3r_fff_data
            slic3r_perimeters
            slic3r_fill
            slic3r_gcode
            slic3r_pipeline
        )
            target_precompile_headers(${_tgt} REUSE_FROM slic3r_core)
            target_compile_options(${_tgt} PRIVATE
                $<$<CXX_COMPILER_ID:Clang,AppleClang>:SHELL:-Xclang -fno-pch-timestamp>
            )
        endforeach ()
    endif ()
endif ()

# Backward-compatible umbrella target for downstream executables and test suites.
add_library(libslic3r INTERFACE)
target_link_libraries(libslic3r INTERFACE
    ${_slic3r_all_sublibs}
    libslic3r_cgal
    Eigen3::Eigen
    admesh
    libnest2d
    miniz
)

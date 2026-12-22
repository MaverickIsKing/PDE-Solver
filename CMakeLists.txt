cmake_minimum_required(VERSION 3.16)
project(PDE-Solver LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(BUILD_PDE_PREVIEW "Display fields, Gaussian splats and heat playback in MiniFB" ON)
if(MSVC)
    add_compile_options("$<$<COMPILE_LANGUAGE:CXX>:/utf-8>")
    add_compile_definitions(NOMINMAX _CRT_SECURE_NO_WARNINGS)
endif()

# Ray hits, steady walks and heat walks share this geometry framework.
add_library(Geometry
    source/Camera.h source/Camera.cpp source/OrbitCamera.h
    source/Scene.cpp source/Scene.h source/BVH.cpp source/SceneObject.cpp source/Primitive.cpp source/Triangle.cpp
    source/Disk.cpp source/Disk.h source/Sphere.cpp source/Sphere.h source/Octree.cpp source/Octree.h
    source/BVH.h source/SceneObject.h source/Primitive.h source/Triangle.h
    source/Common.h source/Ray.h source/MemoryPool.h)
target_include_directories(Geometry PUBLIC source glm)

find_package(Threads REQUIRED)
add_library(Walks
    source/PDESolver.cpp source/PDESolver.h source/PDEProbes.h source/PDESampler.h source/PDEKernel.h
    source/PDEThreads.h source/VariableSolver.cpp source/HeatSolver.cpp source/HeatWalk.h source/HeatProbes.cpp)
target_link_libraries(Walks PUBLIC Geometry Threads::Threads)
add_library(Gaussians
    source/Material.cpp source/Material.h source/Light.cpp source/Light.h source/Texture.h source/Texture.cpp source/stb_image.h
    source/GaussianScene.h source/GaussianScene.cpp source/GaussianPLY.cpp
    source/GaussianGraph.h source/GaussianGraph.cpp source/GaussianRGB.cpp source/GaussianProbes.cpp
    source/GaussianSolver.h source/GaussianSolver.cpp
    source/GaussianCapture.cpp source/GaussianCapture.h source/PlaneViews.cpp
    source/GaussianDenoise.h source/GaussianDenoise.cpp
    source/GaussianRenderer.h source/GaussianRenderer.cpp)
target_link_libraries(Gaussians PUBLIC Walks)
add_library(Display
    source/display/Canvas.cpp source/display/Canvas.h source/display/ColorMap.h
    source/display/Display.cpp source/display/Display.h source/display/DisplayLayout.cpp)
target_include_directories(Display PUBLIC source)
add_library(Images
    source/ComparisonImage.cpp source/ComparisonImage.h
    source/ImageScore.cpp source/ImageScore.h
    source/ColorImage.cpp source/ColorImage.h source/PDEImage.cpp source/PDEImage.h
    source/GaussianImage.cpp source/GaussianImage.h)
target_link_libraries(Images PUBLIC Gaussians Display)
add_executable(PDESolver
    source/PDEMain.cpp source/PDESettings.h source/PDESettings.cpp source/PDEPrompts.cpp
    source/PDEExamples.cpp source/GaussianExamples.cpp source/PDEPreview.h)
target_link_libraries(PDESolver PRIVATE Images)

# Rebuild the fitted inputs offline. Running this target never alters the
# tracked archive. Normal builds only unpack the small prepared examples.
add_executable(PrepareModels EXCLUDE_FROM_ALL tests/PrepareModels.cpp)
target_link_libraries(PrepareModels PRIVATE Images)
add_custom_target(prepare_models
    COMMAND $<TARGET_FILE:PrepareModels> "${CMAKE_CURRENT_SOURCE_DIR}/scenes/mesh" "${CMAKE_CURRENT_BINARY_DIR}/prepared"
    COMMAND ${CMAKE_COMMAND} -E chdir "${CMAKE_CURRENT_BINARY_DIR}/prepared"
        ${CMAKE_COMMAND} -E tar cf ../models.zip --format=zip studio.ply plane.ply
            plane-0.bmp plane-1.bmp plane-2.bmp plane-3.bmp plane-4.bmp plane-5.bmp
    DEPENDS PrepareModels USES_TERMINAL VERBATIM)

# The IDE, command-line build and install tree all use the same assets.
set(MODEL_ARCHIVE "${CMAKE_CURRENT_SOURCE_DIR}/scenes/models.zip")
set(MODEL_DIR "${CMAKE_CURRENT_BINARY_DIR}/models")
file(MAKE_DIRECTORY "${MODEL_DIR}")
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${MODEL_ARCHIVE}")
execute_process(COMMAND ${CMAKE_COMMAND} -E tar xf "${MODEL_ARCHIVE}"
    WORKING_DIRECTORY "${MODEL_DIR}" RESULT_VARIABLE model_status)
if(NOT model_status STREQUAL "0")
    message(FATAL_ERROR "Could not unpack the bundled Gaussian models from ${MODEL_ARCHIVE}")
endif()
set_property(TARGET PDESolver APPEND PROPERTY LINK_DEPENDS "${MODEL_ARCHIVE}")
set(PDE_ASSETS
    spot_smooth.obj spot_texture.png spot-README.txt
    cube.obj
    blub.obj blub_texture.png blub-README.txt
    plane.obj plane.png plane-README.txt)
list(TRANSFORM PDE_ASSETS PREPEND "${CMAKE_CURRENT_SOURCE_DIR}/scenes/mesh/")
set(STUDIO_DIR "${CMAKE_CURRENT_SOURCE_DIR}/scenes/mesh/studio")
file(GLOB STUDIO_PHOTOS CONFIGURE_DEPENDS "${STUDIO_DIR}/[0-9][0-9][0-9][0-9].png")
set(STUDIO_ASSETS ${STUDIO_PHOTOS} "${STUDIO_DIR}/socket.obj"
    "${STUDIO_DIR}/train.txt" "${STUDIO_DIR}/validation.txt" "${STUDIO_DIR}/test.txt" "${STUDIO_DIR}/README.md")
add_custom_command(TARGET PDESolver POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E make_directory "$<TARGET_FILE_DIR:PDESolver>/scenes/mesh"
    COMMAND ${CMAKE_COMMAND} -E copy_if_different ${PDE_ASSETS} "$<TARGET_FILE_DIR:PDESolver>/scenes/mesh"
    COMMAND ${CMAKE_COMMAND} -E make_directory "$<TARGET_FILE_DIR:PDESolver>/scenes/mesh/studio"
    COMMAND ${CMAKE_COMMAND} -E copy_directory "${MODEL_DIR}" "$<TARGET_FILE_DIR:PDESolver>/scenes/models"
    COMMAND ${CMAKE_COMMAND} -E copy_if_different ${STUDIO_ASSETS} "$<TARGET_FILE_DIR:PDESolver>/scenes/mesh/studio"
    VERBATIM)
# Optional repeated measurement target. Runs only when explicitly selected.
add_executable(BenchmarkSolvers EXCLUDE_FROM_ALL tests/BenchmarkSolvers.cpp)
target_link_libraries(BenchmarkSolvers PRIVATE Gaussians)
set(BENCHMARK_WORKERS 6 CACHE STRING "CPU workers for the matched solver benchmark")
add_custom_target(compare_solvers
    COMMAND $<TARGET_FILE:BenchmarkSolvers> "${MODEL_DIR}" "${CMAKE_CURRENT_BINARY_DIR}/solver-timings.csv"
            ${BENCHMARK_WORKERS} 20
    DEPENDS BenchmarkSolvers USES_TERMINAL VERBATIM)
add_custom_target(compare_views
    COMMAND ${CMAKE_COMMAND} "-DSOLVER=$<TARGET_FILE:PDESolver>" -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/BenchmarkViews.cmake"
    DEPENDS PDESolver USES_TERMINAL VERBATIM)
set_property(TARGET PDESolver PROPERTY VS_DEBUGGER_WORKING_DIRECTORY "$<TARGET_FILE_DIR:PDESolver>")

# Keep a movable installation self-contained, including dependency notices.
install(TARGETS PDESolver RUNTIME DESTINATION .)
install(FILES ${PDE_ASSETS} DESTINATION scenes/mesh)
install(DIRECTORY "${MODEL_DIR}/" DESTINATION scenes/models)
install(FILES ${STUDIO_ASSETS} DESTINATION scenes/mesh/studio)
install(FILES glm/copying.txt DESTINATION licenses RENAME glm.txt)
install(FILES source/display/OFL.txt DESTINATION licenses RENAME IBM-Plex.txt)
install(FILES source/tiny_obj_loader.h source/stb_image.h DESTINATION licenses)

if(BUILD_PDE_PREVIEW)
    set(MINIFB_BUILD_EXAMPLES OFF CACHE BOOL "Build MiniFB demos")
    add_subdirectory(minifb EXCLUDE_FROM_ALL)
    target_sources(PDESolver PRIVATE source/PDEPreview.cpp)
    target_link_libraries(PDESolver PRIVATE minifb)
    target_compile_definitions(PDESolver PRIVATE PDE_WITH_MINIFB)
    install(FILES minifb/LICENSE DESTINATION licenses RENAME MiniFB.txt)
endif()

set_property(DIRECTORY PROPERTY VS_STARTUP_PROJECT PDESolver)

include(CTest)
if(BUILD_TESTING)
    add_executable(SolverTests tests/TestSolver.cpp)
    target_link_libraries(SolverTests PRIVATE Walks)
    add_test(NAME solver_math COMMAND SolverTests "${CMAKE_CURRENT_SOURCE_DIR}/scenes/mesh/cube.obj")
    add_executable(HeatTests tests/TestHeat.cpp)
    target_link_libraries(HeatTests PRIVATE Walks)
    add_test(NAME heat_math COMMAND HeatTests "${CMAKE_CURRENT_SOURCE_DIR}/scenes/mesh/cube.obj")
    add_test(NAME heat_spot COMMAND PDESolver --case heat --size 48 --frames 11 --save no)
    add_test(NAME heat_probes COMMAND PDESolver --method wop --case heat --size 32 --walks 16 --frames 11 --save no)
    set_tests_properties(heat_probes PROPERTIES PASS_REGULAR_EXPRESSION "[1-9][0-9]* reused exits")
    add_test(NAME invalid_heat_duration COMMAND PDESolver --case heat --duration 0 --save no)
    add_test(NAME invalid_heat_method COMMAND PDESolver --case heat --method invalid --save no)
    add_test(NAME invalid_heat_walks COMMAND PDESolver --walks 0 --case heat --save no)
    set_tests_properties(invalid_heat_duration invalid_heat_method invalid_heat_walks PROPERTIES WILL_FAIL TRUE)
    add_test(NAME spot_smoke COMMAND PDESolver --size 36 --walks 12 --out smoke)
    add_test(NAME poisson_spheres COMMAND PDESolver --case poisson --method wos --size 24 --walks 8 --out poisson)
    add_test(NAME invalid_threads COMMAND PDESolver --threads 0 --save no)
    add_test(NAME invalid_walks COMMAND PDESolver --walks 0)
    add_test(NAME open_mesh COMMAND PDESolver --mesh "${CMAKE_CURRENT_SOURCE_DIR}/tests/open.obj")
    set_tests_properties(invalid_threads invalid_walks open_mesh PROPERTIES WILL_FAIL TRUE)
    add_test(NAME interactive_setup COMMAND ${CMAKE_COMMAND}
        "-DSOLVER=$<TARGET_FILE:PDESolver>" -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/TestInteractive.cmake")

    add_executable(GraphTests tests/TestGraph.cpp)
    target_link_libraries(GraphTests PRIVATE Gaussians)
    add_test(NAME graph_math COMMAND GraphTests)
    add_executable(RGBTests tests/TestRGB.cpp)
    target_link_libraries(RGBTests PRIVATE Gaussians)
    add_test(NAME rgb_probes COMMAND RGBTests)
    add_executable(VariableTests tests/TestVariable.cpp)
    target_link_libraries(VariableTests PRIVATE Gaussians)
    add_test(NAME variable_math COMMAND VariableTests "${CMAKE_CURRENT_SOURCE_DIR}/scenes/mesh/cube.obj")
    add_executable(ComparisonTests tests/TestComparison.cpp)
    target_link_libraries(ComparisonTests PRIVATE Images)
    add_test(NAME comparison_math COMMAND ComparisonTests "${STUDIO_DIR}")
    add_test(NAME mesh_free_workflow COMMAND ${CMAKE_COMMAND}
        "-DSOLVER=$<TARGET_FILE:PDESolver>" -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/TestMeshFree.cmake")
    add_test(NAME comparison_workflow COMMAND ${CMAKE_COMMAND}
        "-DSOLVER=$<TARGET_FILE:PDESolver>" -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/TestComparisonCLI.cmake")
    add_executable(GaussianIOTests tests/TestGaussianIO.cpp)
    target_link_libraries(GaussianIOTests PRIVATE Images)
    add_test(NAME gaussian_io COMMAND GaussianIOTests "${CMAKE_CURRENT_BINARY_DIR}/test-gaussian-io")
    add_executable(RestorationTests tests/TestRestoration.cpp)
    target_link_libraries(RestorationTests PRIVATE Images)
    add_test(NAME restoration COMMAND RestorationTests "${CMAKE_CURRENT_SOURCE_DIR}/scenes/mesh")
    add_test(NAME gaussian_workflow COMMAND ${CMAKE_COMMAND}
        "-DSOLVER=$<TARGET_FILE:PDESolver>" "-DMESH_DIR=${CMAKE_CURRENT_SOURCE_DIR}/scenes/mesh"
        "-DOPEN_MESH=${CMAKE_CURRENT_SOURCE_DIR}/tests/open.obj"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/TestGaussianCLI.cmake")
    add_executable(DisplayTests tests/TestDisplay.cpp)
    target_link_libraries(DisplayTests PRIVATE Display)
    add_test(NAME display_controls COMMAND DisplayTests)

    add_executable(SceneTests tests/TestScene.cpp)
    target_link_libraries(SceneTests PRIVATE Walks)
    add_test(NAME scene_geometry COMMAND SceneTests "${CMAKE_CURRENT_SOURCE_DIR}/scenes/mesh/cube.obj")
endif()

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

# Optional repeated measurement target. Runs only when explicitly selected.
add_executable(BenchmarkBrush EXCLUDE_FROM_ALL tests/BenchmarkBrush.cpp)
target_link_libraries(BenchmarkBrush PRIVATE Images)
set(BENCHMARK_WORKERS 6 CACHE STRING "CPU workers for the local brush benchmark")
add_custom_target(compare_brush
    COMMAND $<TARGET_FILE:BenchmarkBrush> "${MODEL_DIR}" "${CMAKE_CURRENT_BINARY_DIR}/brush-timings.csv"
            ${BENCHMARK_WORKERS} 20
    DEPENDS BenchmarkBrush USES_TERMINAL VERBATIM)
add_custom_target(compare_views
    COMMAND ${CMAKE_COMMAND} "-DSOLVER=$<TARGET_FILE:PDESolver>" -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/BenchmarkViews.cmake"
    DEPENDS PDESolver USES_TERMINAL VERBATIM)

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

add_executable(BrushTests tests/TestBrush.cpp)
target_link_libraries(BrushTests PRIVATE Images)
add_test(NAME local_brush COMMAND BrushTests "${MODEL_DIR}")
add_test(NAME edit_workflow COMMAND ${CMAKE_COMMAND}
    "-DSOLVER=$<TARGET_FILE:PDESolver>" -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/TestEdit.cmake")

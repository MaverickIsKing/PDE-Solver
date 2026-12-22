cmake_minimum_required(VERSION 3.16)
project(PDE-Solver LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(BUILD_PDE_PREVIEW "Display PDE results and heat playback in MiniFB" ON)
if(MSVC)
    add_compile_options("$<$<COMPILE_LANGUAGE:CXX>:/utf-8>")
    add_compile_definitions(NOMINMAX _CRT_SECURE_NO_WARNINGS)
endif()

# Ray hits, steady walks and heat walks share this geometry framework.
add_library(Geometry
    source/Scene.cpp source/Scene.h source/BVH.cpp source/SceneObject.cpp source/Primitive.cpp source/Triangle.cpp
    source/Disk.cpp source/Disk.h source/Sphere.cpp source/Sphere.h source/Octree.cpp source/Octree.h
    source/BVH.h source/SceneObject.h source/Primitive.h source/Triangle.h
    source/Common.h source/Ray.h source/MemoryPool.h)
target_include_directories(Geometry PUBLIC source glm)

find_package(Threads REQUIRED)
add_library(Walks
    source/PDESolver.cpp source/PDESolver.h source/PDEProbes.h source/PDESampler.h source/PDEKernel.h
    source/PDEThreads.h source/HeatSolver.cpp source/HeatWalk.h source/HeatProbes.cpp)
target_link_libraries(Walks PUBLIC Geometry Threads::Threads)
add_executable(PDESolver source/PDEMain.cpp source/PDEImage.cpp source/PDEImage.h)
target_link_libraries(PDESolver PRIVATE Walks)

# Both built-in choices should work from a terminal or the IDE's working directory.
add_custom_command(TARGET PDESolver POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E make_directory "$<TARGET_FILE_DIR:PDESolver>/scenes/mesh"
    COMMAND ${CMAKE_COMMAND} -E copy_if_different
        "${CMAKE_CURRENT_SOURCE_DIR}/scenes/mesh/spot_smooth.obj"
        "${CMAKE_CURRENT_SOURCE_DIR}/scenes/mesh/cube.obj"
        "$<TARGET_FILE_DIR:PDESolver>/scenes/mesh"
    VERBATIM)
set_property(TARGET PDESolver PROPERTY VS_DEBUGGER_WORKING_DIRECTORY "$<TARGET_FILE_DIR:PDESolver>")

if(BUILD_PDE_PREVIEW)
    set(MINIFB_BUILD_EXAMPLES OFF CACHE BOOL "Build MiniFB demos")
    add_subdirectory(minifb EXCLUDE_FROM_ALL)
    target_sources(PDESolver PRIVATE source/PDEPreview.cpp)
    target_link_libraries(PDESolver PRIVATE minifb)
    target_compile_definitions(PDESolver PRIVATE PDE_WITH_MINIFB)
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

    add_executable(SceneTests tests/TestScene.cpp)
    target_link_libraries(SceneTests PRIVATE Walks)
    add_test(NAME scene_geometry COMMAND SceneTests "${CMAKE_CURRENT_SOURCE_DIR}/scenes/mesh/cube.obj")
endif()

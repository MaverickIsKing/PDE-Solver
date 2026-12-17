cmake_minimum_required(VERSION 3.16)
project(PDE-Solver LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(BUILD_RENDERER "Build the original MaverickRenderer preview with MiniFB" ON)
if(MSVC)
    add_compile_options("$<$<COMPILE_LANGUAGE:CXX>:/utf-8>")
    add_compile_definitions(NOMINMAX _CRT_SECURE_NO_WARNINGS)
endif()

# Both programs use the renderer's OBJ loader, world-space triangles and BVH.
# Keep windowing and shading out of the solver's link dependencies.
add_library(Geometry
    source/BVH.cpp source/SceneObject.cpp source/Primitive.cpp source/Triangle.cpp
    source/BVH.h source/SceneObject.h source/Primitive.h source/Triangle.h
    source/Common.h source/Ray.h source/MemoryPool.h)
target_include_directories(Geometry PUBLIC source glm)

add_library(Walks source/PDESolver.cpp source/PDESolver.h source/PDESampler.h)
target_link_libraries(Walks PUBLIC Geometry)
add_executable(PDESolver source/PDEMain.cpp)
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

if(BUILD_RENDERER)
    find_package(Threads REQUIRED)
    set(MINIFB_BUILD_EXAMPLES OFF CACHE BOOL "Build MiniFB demos")
    add_subdirectory(minifb EXCLUDE_FROM_ALL)

    # Scene loading and ray queries can also be tested without opening a window.
    add_library(Scene
        source/Camera.cpp source/Disk.cpp source/Light.cpp source/Material.cpp
        source/Octree.cpp source/Scene.cpp source/SceneLoader.cpp source/Sphere.cpp
        source/Texture.cpp source/tinyxml2.cpp)
    target_link_libraries(Scene PUBLIC Geometry)
    add_executable(MaverickRenderer source/main.cpp source/Renderer.cpp source/Renderer.h)
    target_link_libraries(MaverickRenderer PRIVATE Scene minifb Threads::Threads)
    target_compile_definitions(MaverickRenderer PRIVATE MAVERICK_SCENE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/scenes")
endif()
set_property(DIRECTORY PROPERTY VS_STARTUP_PROJECT PDESolver)

include(CTest)
if(BUILD_TESTING)
    add_executable(SolverTests tests/TestSolver.cpp)
    target_link_libraries(SolverTests PRIVATE Walks)
    add_test(NAME solver_math COMMAND SolverTests "${CMAKE_CURRENT_SOURCE_DIR}/scenes/mesh/cube.obj")
    add_test(NAME spot_smoke COMMAND PDESolver --size 36 --walks 12 --out smoke)
    add_test(NAME poisson_spheres COMMAND PDESolver --case poisson --method wos --size 24 --walks 8 --out poisson)
    add_test(NAME invalid_walks COMMAND PDESolver --walks 0)
    add_test(NAME open_mesh COMMAND PDESolver --mesh "${CMAKE_CURRENT_SOURCE_DIR}/tests/open.obj")
    set_tests_properties(invalid_walks open_mesh PROPERTIES WILL_FAIL TRUE)
    add_test(NAME interactive_setup COMMAND ${CMAKE_COMMAND}
        "-DSOLVER=$<TARGET_FILE:PDESolver>" -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/TestInteractive.cmake")

    if(BUILD_RENDERER)
        add_executable(SceneTests tests/TestScene.cpp)
        target_link_libraries(SceneTests PRIVATE Scene Walks)
        add_test(NAME renderer_scene COMMAND SceneTests "${CMAKE_CURRENT_SOURCE_DIR}/scenes/scene19_2.xml")
    endif()
endif()

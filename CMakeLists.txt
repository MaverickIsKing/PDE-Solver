cmake_minimum_required(VERSION 3.16)
project(PDE-Solver LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Geometry, CPU integration and optional CUDA paths are independent targets.
option(PDE_ENABLE_CUDA "Compile the optional NVIDIA WoS and WoP module" OFF)
if(MSVC)
    add_compile_options("$<$<COMPILE_LANGUAGE:CXX>:/utf-8>")
    add_compile_definitions(NOMINMAX _CRT_SECURE_NO_WARNINGS)
endif()

add_library(Geometry geometry/BVH.cpp geometry/Mesh.cpp geometry/BVH.h geometry/FlatBoundary.h)
target_include_directories(Geometry PUBLIC geometry third_party/glm PRIVATE third_party/tinyobjloader)

add_library(Walks pde/Solver.cpp pde/Solver.h pde/Probes.h pde/Sampling.h pde/Benchmarks.h)
target_include_directories(Walks PUBLIC pde)
target_link_libraries(Walks PUBLIC Geometry)

add_executable(PDESolver pde/main.cpp)
target_link_libraries(PDESolver PRIVATE Walks)

# Only the CUDA preset enables the device language. Keep it at top level so
# the CLI and test executable can link the CUDA runtime through CMake.
if(PDE_ENABLE_CUDA)
    if(CMAKE_VERSION VERSION_LESS 3.24)
        message(FATAL_ERROR "The CUDA build requires CMake 3.24 or newer.")
    endif()
    enable_language(CUDA)
    add_subdirectory(cuda)
    target_link_libraries(PDESolver PRIVATE CudaWalks)
    target_compile_definitions(PDESolver PRIVATE PDE_WITH_CUDA=1)
endif()

# F5 works from the build tree, and a copied binary can find its nearby mesh.
set_property(DIRECTORY PROPERTY VS_STARTUP_PROJECT PDESolver)
set_property(TARGET PDESolver PROPERTY VS_DEBUGGER_WORKING_DIRECTORY "$<TARGET_FILE_DIR:PDESolver>")
add_custom_command(TARGET PDESolver POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E make_directory "$<TARGET_FILE_DIR:PDESolver>/meshes"
    COMMAND ${CMAKE_COMMAND} -E copy_if_different
        "${CMAKE_CURRENT_SOURCE_DIR}/meshes/spot_smooth.obj"
        "$<TARGET_FILE_DIR:PDESolver>/meshes/spot_smooth.obj"
    VERBATIM)

include(CTest)
if(BUILD_TESTING)
    add_executable(SolverTests tests/TestSolver.cpp)
    target_link_libraries(SolverTests PRIVATE Walks)
    # Test the same stackless traversal on machines without a CUDA toolkit.
    target_include_directories(SolverTests PRIVATE cuda)
    if(PDE_ENABLE_CUDA)
        add_executable(CudaTests tests/TestCuda.cpp)
        target_link_libraries(CudaTests PRIVATE CudaWalks)
        add_test(NAME cuda_math COMMAND CudaTests "${CMAKE_CURRENT_SOURCE_DIR}/meshes/cube.obj")
        set_tests_properties(cuda_math PROPERTIES SKIP_RETURN_CODE 77)
    endif()
    add_test(NAME solver_math COMMAND SolverTests "${CMAKE_CURRENT_SOURCE_DIR}/meshes/cube.obj")
    add_test(NAME spot_smoke COMMAND PDESolver --backend cpu --size 36 --walks 12 --out smoke)
    add_test(NAME invalid_walks COMMAND PDESolver --walks 0)
    add_test(NAME open_mesh COMMAND PDESolver --backend cpu --mesh "${CMAKE_CURRENT_SOURCE_DIR}/tests/open.obj")
    set_tests_properties(invalid_walks open_mesh PROPERTIES WILL_FAIL TRUE)
endif()

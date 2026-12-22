cmake_minimum_required(VERSION 3.16)
project(PDE-Solver LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/lib")

option(BUILD_TESTING "Build the verification suite and enable optional benchmarks" OFF)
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
    source/BrushStroke.h source/GaussianBrush.h source/GaussianBrush.cpp
    source/ComparisonImage.cpp source/ComparisonImage.h
    source/ImageScore.cpp source/ImageScore.h
    source/ColorImage.cpp source/ColorImage.h source/PDEImage.cpp source/PDEImage.h
    source/GaussianImage.cpp source/GaussianImage.h)
target_link_libraries(Images PUBLIC Gaussians Display)
add_executable(PDESolver
    source/PDEMain.cpp source/PDESettings.h source/PDESettings.cpp source/PDEPrompts.cpp
    source/PDEExamples.cpp source/GaussianExamples.cpp source/PDEPreview.h)
target_link_libraries(PDESolver PRIVATE Images)

# The IDE, command-line build and install tree all use the same assets.
set(MODEL_ARCHIVE "${CMAKE_CURRENT_SOURCE_DIR}/scenes/models.zip")
set(MODEL_DIR "${CMAKE_CURRENT_BINARY_DIR}/CMakeFiles/models")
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

# The default build has one application and no benchmark executables.
if(BUILD_TESTING)
    include(CTest)
    include(tests/Tests.cmake)
endif()

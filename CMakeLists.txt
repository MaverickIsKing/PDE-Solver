cmake_minimum_required(VERSION 3.16)
project(PDE-Solver LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/lib")
option(BUILD_PDE_PREVIEW "Open the interactive MiniFB editor" ON)
option(BUILD_TESTING "Enable editor tests and the optional WoP study" OFF)
if(MSVC)
    add_compile_options("$<$<COMPILE_LANGUAGE:CXX>:/utf-8>")
    add_compile_definitions(NOMINMAX _CRT_SECURE_NO_WARNINGS)
endif()

find_package(Threads REQUIRED)
add_library(GaussianEditor STATIC
    source/Common.h source/Camera.cpp source/Camera.h source/OrbitCamera.h source/Ray.h
    source/GaussianScene.cpp source/GaussianScene.h source/GaussianPLY.cpp
    source/GaussianGraph.cpp source/GaussianGraph.h source/GaussianRGB.cpp source/GaussianRGB.h
    source/GaussianSharing.cpp source/GaussianSharing.h
    source/GaussianRenderer.cpp source/GaussianRenderer.h source/PDEThreads.h
    source/GaussianBrush.cpp source/GaussianBrush.h source/BrushStroke.h
    source/PDEImage.cpp source/PDEImage.h source/display/Canvas.cpp source/display/Canvas.h
    source/display/Display.cpp source/display/DisplayLayout.cpp source/display/Display.h)
target_include_directories(GaussianEditor PUBLIC source glm)
target_link_libraries(GaussianEditor PUBLIC Threads::Threads)
add_executable(PDESolver source/PDEMain.cpp source/PDEPreview.h)
target_link_libraries(PDESolver PRIVATE GaussianEditor)
if(BUILD_PDE_PREVIEW)
    set(MINIFB_BUILD_EXAMPLES OFF CACHE BOOL "Build MiniFB demos")
    add_subdirectory(minifb EXCLUDE_FROM_ALL)
    target_sources(PDESolver PRIVATE source/PDEPreview.cpp)
    target_link_libraries(PDESolver PRIVATE minifb)
    target_compile_definitions(PDESolver PRIVATE PDE_WITH_MINIFB)
    install(FILES minifb/LICENSE DESTINATION licenses RENAME MiniFB.txt)
endif()
set_property(DIRECTORY PROPERTY VS_STARTUP_PROJECT PDESolver)
set_property(TARGET PDESolver PROPERTY VS_DEBUGGER_WORKING_DIRECTORY "$<TARGET_FILE_DIR:PDESolver>")

# Extract the two fitted models locally. No download, training or mesh conversion.
set(MODEL_ARCHIVE "${CMAKE_CURRENT_SOURCE_DIR}/scenes/models.zip")
set(MODEL_DIR "${CMAKE_CURRENT_BINARY_DIR}/CMakeFiles/models")
set(MODELS "${MODEL_DIR}/plane.ply" "${MODEL_DIR}/studio.ply")
file(MAKE_DIRECTORY "${MODEL_DIR}")
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${MODEL_ARCHIVE}")
execute_process(COMMAND ${CMAKE_COMMAND} -E tar xf "${MODEL_ARCHIVE}"
    WORKING_DIRECTORY "${MODEL_DIR}" RESULT_VARIABLE model_status)
if(NOT model_status EQUAL 0)
    message(FATAL_ERROR "Could not unpack ${MODEL_ARCHIVE}")
endif()
set(NOTICE "${CMAKE_CURRENT_SOURCE_DIR}/scenes/README.md")
set_property(TARGET PDESolver APPEND PROPERTY LINK_DEPENDS "${MODEL_ARCHIVE}" "${NOTICE}")
add_custom_command(TARGET PDESolver POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E make_directory "$<TARGET_FILE_DIR:PDESolver>/scenes/models"
    COMMAND ${CMAKE_COMMAND} -E copy_if_different ${MODELS} "$<TARGET_FILE_DIR:PDESolver>/scenes/models"
    COMMAND ${CMAKE_COMMAND} -E copy_if_different "${NOTICE}" "$<TARGET_FILE_DIR:PDESolver>/scenes"
    VERBATIM)
install(TARGETS PDESolver RUNTIME DESTINATION .)
install(FILES ${MODELS} DESTINATION scenes/models)
install(FILES "${NOTICE}" DESTINATION scenes)
install(FILES glm/copying.txt DESTINATION licenses RENAME glm.txt)
install(FILES source/display/OFL.txt DESTINATION licenses RENAME IBM-Plex.txt)

if(BUILD_TESTING)
    enable_testing()
    add_executable(BrushTests tests/TestBrush.cpp)
    add_executable(GaussianIOTests tests/TestGaussianIO.cpp)
    target_link_libraries(BrushTests PRIVATE GaussianEditor)
    target_link_libraries(GaussianIOTests PRIVATE GaussianEditor)
    add_test(NAME gaussian_io COMMAND GaussianIOTests "${CMAKE_CURRENT_BINARY_DIR}/io")
    add_test(NAME brush COMMAND BrushTests "${MODEL_DIR}")
    add_test(NAME edit_workflow COMMAND ${CMAKE_COMMAND} "-DAPP=$<TARGET_FILE:PDESolver>"
        "-DWORK=${CMAKE_CURRENT_BINARY_DIR}/workflow" -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/TestEdit.cmake")

    add_executable(BenchmarkBrush tests/BenchmarkBrush.cpp)
    target_link_libraries(BenchmarkBrush PRIVATE GaussianEditor)
    add_custom_target(compare_brush
        COMMAND BenchmarkBrush "${MODEL_DIR}" "${CMAKE_CURRENT_BINARY_DIR}/brush-timings.csv"
        DEPENDS BenchmarkBrush USES_TERMINAL VERBATIM)

    add_executable(ScaleBrush tests/ScaleBrush.cpp)
    target_link_libraries(ScaleBrush PRIVATE GaussianEditor)
    add_custom_target(scale_brush
        COMMAND ScaleBrush "${MODEL_DIR}" 10000000
        DEPENDS ScaleBrush USES_TERMINAL VERBATIM)
endif()

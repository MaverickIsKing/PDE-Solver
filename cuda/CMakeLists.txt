# A separate static library keeps NVCC and cuRAND out of a CPU-only build.
add_library(CudaWalks STATIC
    CudaWalks.h CudaWalks.cpp Kernel.h WalkGeometry.h ProbeData.h ProbeKernel.h WalkKernel.cu)
target_include_directories(CudaWalks PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}")
target_link_libraries(CudaWalks PUBLIC Walks)
set_target_properties(CudaWalks PROPERTIES CUDA_STANDARD 17 CUDA_STANDARD_REQUIRED ON)

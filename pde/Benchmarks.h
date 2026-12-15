#pragma once

// CPU and CUDA share the same boundary conditions. The solver only evaluates
// these at a boundary projection. The CLI uses the interior extension for RMSE.
#ifdef __CUDACC__
#define PDE_HOST_DEVICE __host__ __device__
#else
#define PDE_HOST_DEVICE
#endif

namespace pde {
enum class BoundaryKind { Harmonic, Poisson, Constant };

PDE_HOST_DEVICE inline double benchmarkSource(BoundaryKind kind) {
    return kind == BoundaryKind::Poisson ? 3.0 : 0.0;
}

PDE_HOST_DEVICE inline double benchmarkValue(BoundaryKind kind, double x, double y, double z) {
    if (kind == BoundaryKind::Constant) return 1.0;
    // The first three terms are harmonic. In 3D, Laplacian(|x|^2) = 6.
    return 0.45 + 0.32*z + 0.25*(y*y-x*x) - benchmarkSource(kind)*(x*x+y*y+z*z)/6.0;
}
} // namespace pde
#undef PDE_HOST_DEVICE

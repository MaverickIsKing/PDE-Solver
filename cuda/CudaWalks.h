#pragma once

#include "Benchmarks.h"
#include "Solver.h"
#include <string>

namespace pde {
// The CUDA backend serves the built-in Dirichlet fields. A general C++
// boundary callback cannot be invoked from device code.
bool cudaAvailable(std::string& reason, bool* noDevice = nullptr);
Result solveCuda(const BVH& domain, const std::vector<Point>& points,
                 const Options& options, BoundaryKind kind);
} // namespace pde

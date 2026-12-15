#pragma once

#include "Benchmarks.h"
#include "WalkGeometry.h"
#include <cstdint>
#include <string>
#include <vector>

namespace pde {
bool cudaAvailable(std::string& reason, bool* noDevice);

namespace cuda_detail {
// Plain geometry and parameters cross the host/device compilation boundary.
std::vector<double> run(const FlatBoundary& mesh, const std::vector<Origin>& origins,
                        int walks, double epsilon, std::uint64_t seed, BoundaryKind kind);
} // namespace cuda_detail
} // namespace pde

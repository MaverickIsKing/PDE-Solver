#pragma once

#include "Benchmarks.h"
#include "WalkGeometry.h"
#include <cstdint>
#include <functional>
#include <vector>

namespace pde::cuda_detail {
// Flatten the CPU cover once. Device code receives the contiguous arrays,
// never std::vector, GLM, or pointers into the CPU spatial index.
struct Ball { Vec center; double radius; };
struct ProbeGrid {
    Vec low, scale;
    std::vector<int> offsets, ids;
    std::vector<Ball> balls;
};

// The first record is the launching probe. Later records carry the source
// accumulated through that exit, so the host can recover the remaining payoff.
struct Exit { int probe; Vec direction; double invPdf, prefix; };
using Collect = std::function<void(const Exit* entries, int count, double payoff)>;

void runProbes(const FlatBoundary& mesh, const ProbeGrid& grid, int walks,
               double epsilon, std::uint64_t seed, BoundaryKind kind,
               const Collect& collect);
} // namespace pde::cuda_detail

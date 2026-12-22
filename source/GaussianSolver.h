#pragma once
#include "GaussianGraph.h"
#include <optional>

namespace GaussianSolver
{
// Radius is the standard deviation as a fraction of the scene half-extent.
// A supplied source is in the original world coordinates of the model.
GaussianField SolveHeat(const GaussianScene& scene, const PDESolver::HeatOptions& options,
                        std::optional<Vector3d> source, double radius, bool keepFrames = true);

// Query a continuous variable-coefficient PDE at the splat centers.
// The enclosing cube is a PDE domain independent of the splat geometry.
GaussianField SolveVolume(const GaussianScene& scene, const PDESolver::Options& options, unsigned workers,
                          double variation, const std::filesystem::path& cube);
} // namespace GaussianSolver

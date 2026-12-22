#pragma once
#include "PDESolver.h"
#include "PDEProbes.h"

namespace HeatWalk
{
void SolveProbes(const BVH& mesh, const PDESolver::HeatProblem& problem, const PDESolver::HeatOptions& options,
                 const std::vector<Vector3d>& points, std::vector<PDEProbes::Query>& interior,
                 const std::vector<double>& times, PDESolver::HeatResult& result);
} // namespace HeatWalk

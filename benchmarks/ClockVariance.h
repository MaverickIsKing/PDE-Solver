#pragma once
#include "HeatPaths.h"

// For a step or rectangular pulse, measure the mean conditional variance
// removed by integrating the first clock, holding the other randomness fixed.
double ClockVariance(const HeatPaths::Cache& cache, const SpaceTimeHeat::Problem& pulse,
                     const std::vector<double>& times, double diffusivity,
                     const std::vector<PDESolver::Result>& expected);

#pragma once
#include "PDESolver.h"

// Case 7 uses the same center, initial data, world units and evaluation
// points in the console and the accuracy benchmark.
class HeatGaussian
{
public:
	HeatGaussian(const PDESolver& solver, const PDESlice& slice, double normalizedDiffusivity);
	void SetDiffusivity(double normalizedDiffusivity);
	double Diffusivity() const { return mDiffusivity; }
	PDESolver::HeatProblem Data() const;
	double Exact(const Vector3d& p, double t) const;

private:
	Vector3d mCenter;
	double mVariance, mLengthSquared, mDiffusivity;
};

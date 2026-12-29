#pragma once
#include "HeatGaussian.h"
#include "HeatPulse.h"
#include "PDEImage.h"
#include <optional>

// Own the estimates as long as the preview borrows them. Keep the same
// geometry cache across edits to the schedule and clock.
class HeatDemo
{
public:
	HeatDemo(const PDESolver& solver, const PDESlice& slice);

	struct PulseOptions
	{
		bool cube, saveSensitivities;
	};
	std::vector<PDEImage> Gaussian(PDESolver::HeatOptions options);
	std::vector<PDEImage> Pulse(PDESolver::HeatOptions options, const HeatPulse::Schedule& pulse,
	                            PulseOptions mode);

private:
	using Reference = std::function<double(const Vector3d&, double)>;
	const PDESolver& mSolver;
	const PDESlice& mSlice;
	double mLength, mCenterZ;
	std::optional<HeatGaussian> mGaussian;
	std::unique_ptr<SpaceTimeHeat> mCache;
	SpaceTimeHeat::Settings mSettings;
	SpaceTimeHeat::Storage mStorage = SpaceTimeHeat::Storage::Boundary;
	std::vector<PDESolver::Result> mFields;

	void Sample(const PDESolver::HeatProblem& problem, const PDESolver::HeatOptions& options);
	std::vector<double> PrepareReplay(const PDESolver::HeatOptions& options, SpaceTimeHeat::Storage storage);
	std::vector<PDEImage> Images(double duration, const Reference& exact) const;
};

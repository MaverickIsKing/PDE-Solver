#pragma once
#include "PDESolver.h"
#include <filesystem>

// The console, MiniFB and the optional files all use the same comparison.
// The slice and solver result are borrowed until the preview closes.
class PDEImage
{
public:
	PDEImage(const PDESlice& slice, const PDESolver::Result& result,
	         const std::function<double(const Vector3d&)>& reference, double time = -1);
	static void ShareScales(std::vector<PDEImage>& frames);
	void PrintStats() const;
	void Save(const std::filesystem::path& prefix) const;
#ifdef PDE_WITH_MINIFB
	static void Show(const std::string& title, const std::vector<PDEImage>& frames);
#endif

private:
	enum View { COMPARISON, ESTIMATE, EXACT, ABS_ERROR, BITMAP_IMAGE };
	struct Range { double low, high; };
	static uint32_t GetColor(double t, bool error);
	std::vector<uint32_t> RenderField(View view) const;
#ifdef PDE_WITH_MINIFB
	std::vector<uint32_t> RenderComparison(double duration, bool playing) const;
#endif

	const PDESlice& mSlice;
	const PDESolver::Result& mResult;
	std::vector<double> mExact;
	Range mEstimateRange, mSharedRange;
	double mRMSE = 0, mStartsRMSE = 0, mMeanError = 0, mMaxError = 0;
	double mTime, mErrorScale;
};

#pragma once
#include "PDESolver.h"
#include "display/Display.h"
#include <filesystem>

// The console, MiniFB and the optional files all use the same comparison.
// The slice and solver result are borrowed until the preview closes.
class PDEImage
{
public:
	PDEImage(const PDESlice& slice, const PDESolver::Result& result,
	         const std::function<double(const Vector3d&)>& reference, double time = -1);
	static void ShareScales(std::vector<PDEImage>& frames);
	static void SaveBitmap(const std::filesystem::path& path, int side, const std::vector<uint32_t>& frame);
	static void SaveBitmap(const std::filesystem::path& path, int width, int height, const std::vector<uint32_t>& frame);
	void PrintStats() const;
	void Save(const std::filesystem::path& prefix) const;
	static Display::Source Preview(const std::string& title, const std::vector<PDEImage>& frames,
	                               const PDESolver::Options& options, unsigned workers);

private:
	enum View { COMPARISON, ESTIMATE, EXACT, ABS_ERROR, BITMAP_IMAGE };
	struct Range { double low, high; };
	std::vector<uint32_t> RenderField(View view) const;

	const PDESlice& mSlice;
	const PDESolver::Result& mResult;
	std::vector<double> mExact;
	Range mEstimateRange, mSharedRange;
	double mRMSE = 0, mStartsRMSE = 0, mMeanError = 0, mMaxError = 0;
	double mTime, mErrorScale;
};

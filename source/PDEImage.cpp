#include "PDEImage.h"
#include <fstream>
#include <iomanip>
#include <stdexcept>

namespace fs = std::filesystem;

namespace
{
// BMP stores rows bottom-up and writes only the blue, green and red bytes.
void SaveBitmap(const fs::path& path, int side, const std::vector<uint32_t>& frame)
{
	const unsigned stride = (3 * side + 3) & ~3u;
	std::vector<unsigned char> data(54 + stride * side, 0);
	auto put = [&](int off, unsigned x, int bytes = 4) {
		for (int i = 0; i < bytes; ++i)
			data[off + i] = static_cast<unsigned char>(x >> (8 * i));
	};
	data[0] = 'B';
	data[1] = 'M';
	put(2, static_cast<unsigned>(data.size()));
	put(10, 54);
	put(14, 40);
	put(18, side);
	put(22, side);
	put(26, 1, 2);
	put(28, 24, 2);
	put(34, stride * side);
	for (int row = 0; row < side; ++row)
		for (int col = 0; col < side; ++col)
			put(54 + (side - 1 - row) * stride + 3 * col, frame[row * side + col], 3);
	std::ofstream out(path, std::ios::binary);
	out.write(reinterpret_cast<const char*>(data.data()), data.size());
	out.close();
	if (!out)
		throw std::runtime_error("Cannot write " + path.string());
}
} // namespace

PDEImage::PDEImage(const PDESlice& slice, const PDESolver::Result& result,
                   const std::function<double(const Vector3d&)>& reference, double time)
    : mSlice(slice), mResult(result), mTime(time)
{
	if (slice.points.empty() || slice.points.size() != slice.pixels.size() ||
	    result.values.size() != slice.points.size())
		throw std::invalid_argument("Missing field samples");

	if (reference)
		mExact.reserve(slice.points.size());
	for (size_t i = 0; i < slice.points.size(); ++i)
	{
		if (!std::isfinite(result.values[i]))
			throw std::runtime_error("Non-finite estimate");
		if (!reference)
			continue;
		// Evaluate the reference only after the solve, once per point.
		const double ref = reference(slice.points[i]);
		const double error = result.values[i] - ref;
		if (!std::isfinite(error))
			throw std::runtime_error("Non-finite estimate");
		mExact.push_back(ref);
		mRMSE += error * error;
		mMeanError += std::abs(error);
		mMaxError = std::max(mMaxError, std::abs(error));
		if (!result.startsOnly.empty())
		{
			const double e = result.startsOnly.at(i) - ref;
			mStartsRMSE += e * e;
		}
	}
	const auto estimate = std::minmax_element(result.values.begin(), result.values.end());
	mEstimateRange = {*estimate.first, *estimate.second};
	mSharedRange = mEstimateRange;
	mErrorScale = mMaxError;
	if (!reference)
		return;
	const double count = static_cast<double>(mExact.size());
	mRMSE = std::sqrt(mRMSE / count);
	mStartsRMSE = std::sqrt(mStartsRMSE / count);
	mMeanError /= count;

	const auto exact = std::minmax_element(mExact.begin(), mExact.end());
	mSharedRange = {std::min(*estimate.first, *exact.first), std::max(*estimate.second, *exact.second)};
}

// Keep colors comparable as the hot spot cools. Per-frame rescaling would
// make the peak look just as bright at the end as it did at the start.
void PDEImage::ShareScales(std::vector<PDEImage>& frames)
{
	Range range{0, 0};
	double error = 0;
	for (const auto& frame : frames)
	{
		range.low = std::min(range.low, frame.mSharedRange.low);
		range.high = std::max(range.high, frame.mSharedRange.high);
		error = std::max(error, frame.mMaxError);
	}
	for (auto& frame : frames)
	{
		frame.mSharedRange = range;
		frame.mErrorScale = error;
	}
}

void PDEImage::PrintAnimationStats(const std::vector<PDEImage>& frames)
{
	if (frames.size() < 2 || frames.back().mExact.empty())
		return;
	// All frames have the same points. Exclude the known initial data,
	// matching GaussianBenchmark's pooled space-time error.
	double sum = 0;
	for (size_t i = 1; i < frames.size(); ++i)
		sum += frames[i].mRMSE * frames[i].mRMSE;
	const size_t count = frames.size() - 1;
	std::cout << "Animation RMSE " << std::sqrt(sum / count) << " over " << count
	          << (count == 1 ? " positive-time frame\n" : " positive-time frames\n");
}

void PDEImage::PrintStats() const
{
	if (mTime >= 0)
		std::cout << "Final time " << mTime << '\n';
	if (!mExact.empty())
	{
		if (!mResult.startsOnly.empty())
			std::cout << "Starts-only RMSE " << mStartsRMSE << '\n';
		std::cout << "RMSE " << mRMSE << " | mean absolute error " << mMeanError
		          << " | max absolute error " << mMaxError << '\n';
	}
	std::cout << "Field range [" << mEstimateRange.low << ", " << mEstimateRange.high << "]\n";
}

// The field and error use distinct palettes. Zero error is always dark,
// even for a constant solution where the error range has zero width.
uint32_t PDEImage::GetColor(double t, bool error)
{
	const Vector3d low = error ? Vector3d(30, 32, 57) : Vector3d(39, 63, 133);
	const Vector3d mid = error ? Vector3d(199, 67, 88) : Vector3d(21, 164, 152);
	const Vector3d high = error ? Vector3d(255, 209, 106) : Vector3d(252, 229, 112);
	const Vector3d rgb = t < 0.5 ? glm::mix(low, mid, 2 * t) : glm::mix(mid, high, 2 * t - 1);
	const auto r = static_cast<uint32_t>(std::lround(rgb.r));
	const auto g = static_cast<uint32_t>(std::lround(rgb.g));
	const auto b = static_cast<uint32_t>(std::lround(rgb.b));
	return 0xff000000u | (r << 16) | (g << 8) | b;
}

std::vector<uint32_t> PDEImage::RenderField(View view) const
{
	// Compare on one scale in MiniFB. Keep the original estimate-only
	// normalization in exported bitmaps so earlier runs remain reproducible.
	const bool error = view == ABS_ERROR;
	const Range range = error ? Range{0, mErrorScale} :
	                    (view == BITMAP_IMAGE && mTime < 0 ? mEstimateRange : mSharedRange);
	std::vector<uint32_t> frame(mSlice.size * mSlice.size, 0xff000000u);
	for (size_t i = 0; i < mResult.values.size(); ++i)
	{
		double value = mResult.values[i];
		if (view == EXACT)
			value = mExact[i];
		else if (error)
			value = std::abs(value - mExact[i]);
		const double t = range.high > range.low ? (value - range.low) / (range.high - range.low)
		                                        : (error ? 0.0 : 0.5);
		frame[mSlice.pixels[i]] = GetColor(t, error);
	}
	return frame;
}

void PDEImage::SetSensitivities(std::vector<double> rate, std::vector<double> diffusivity)
{
	if (rate.size() != mResult.values.size() || diffusivity.size() != rate.size())
		throw std::invalid_argument("Incomplete heat sensitivities.");
	for (size_t i = 0; i < rate.size(); ++i)
		if (!std::isfinite(rate[i]) || !std::isfinite(diffusivity[i]))
			throw std::overflow_error("Non-finite heat sensitivity.");
	mRate = std::move(rate);
	mDiffusivityDerivative = std::move(diffusivity);
}

void PDEImage::Save(const fs::path& prefix) const
{
	if (!prefix.parent_path().empty())
		fs::create_directories(prefix.parent_path());
	const auto csv = prefix.string() + ".csv", bmp = prefix.string() + ".bmp";
	const bool paired = !mResult.startsOnly.empty();
	std::ofstream out(csv);
	out << "col,row,x,y,z," << (mExact.empty() ? "estimate" : "exact,estimate,error") << (paired ? ",starts_only" : "")
	    << (mRate.empty() ? "" : ",du_dt,du_dkappa")
	    << (mTime >= 0 ? ",time" : "") << '\n' << std::setprecision(17);
	for (size_t i = 0; i < mResult.values.size(); ++i)
	{
		const auto& p = mSlice.points[i];
		const double estimate = mResult.values[i];
		out << mSlice.pixels[i] % mSlice.size << ',' << mSlice.pixels[i] / mSlice.size << ','
		    << p.x << ',' << p.y << ',' << p.z << ',';
		if (mExact.empty())
			out << estimate;
		else
			out << mExact[i] << ',' << estimate << ',' << estimate - mExact[i];
		if (paired)
			out << ',' << mResult.startsOnly[i];
		if (!mRate.empty())
			out << ',' << mRate[i] << ',' << mDiffusivityDerivative[i];
		if (mTime >= 0)
			out << ',' << mTime;
		out << '\n';
	}
	out.close();
	if (!out)
		throw std::runtime_error("Cannot write " + csv);
	SaveBitmap(bmp, mSlice.size, RenderField(BITMAP_IMAGE));
	std::cout << "Samples  " << fs::absolute(csv).string() << '\n'
	          << "Image    " << fs::absolute(bmp).string() << '\n';
}

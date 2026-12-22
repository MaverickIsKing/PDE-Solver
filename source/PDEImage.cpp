#include "PDEImage.h"
#include <fstream>
#include <iomanip>
#include <stdexcept>

namespace fs = std::filesystem;

// BMP stores rows bottom-up and writes only the blue, green and red bytes.
void PDEImage::SaveBitmap(const fs::path& path, int side, const std::vector<uint32_t>& frame)
{
	SaveBitmap(path, side, side, frame);
}

void PDEImage::SaveBitmap(const fs::path& path, int width, int height, const std::vector<uint32_t>& frame)
{
	if (width <= 0 || width > 2048 || height <= 0 || height > 4096 || frame.size() != size_t(width) * height)
		throw std::invalid_argument("Invalid bitmap dimensions.");
	const unsigned stride = (3 * width + 3) & ~3u;
	std::vector<unsigned char> data(54 + stride * height, 0);
	auto put = [&](int off, unsigned x, int bytes = 4) {
		for (int i = 0; i < bytes; ++i)
			data[off + i] = static_cast<unsigned char>(x >> (8 * i));
	};
	data[0] = 'B';
	data[1] = 'M';
	put(2, static_cast<unsigned>(data.size()));
	put(10, 54);
	put(14, 40);
	put(18, width);
	put(22, height);
	put(26, 1, 2);
	put(28, 24, 2);
	put(34, stride * height);
	for (int row = 0; row < height; ++row)
		for (int col = 0; col < width; ++col)
			put(54 + (height - 1 - row) * stride + 3 * col, frame[row * width + col], 3);
	std::ofstream out(path, std::ios::binary);
	out.write(reinterpret_cast<const char*>(data.data()), data.size());
	out.close();
	if (!out)
		throw std::runtime_error("Cannot write " + path.string());
}

PDEImage::PDEImage(const PDESlice& slice, const PDESolver::Result& result,
                   const std::function<double(const Vector3d&)>& reference, double time)
    : mSlice(slice), mResult(result), mTime(time)
{
	if (slice.size < 1 || slice.size > 2048 || slice.points.empty() || slice.points.size() != slice.pixels.size() ||
	    result.values.size() != slice.points.size() ||
	    (!result.startsOnly.empty() && result.startsOnly.size() != slice.points.size()) ||
	    !std::all_of(slice.pixels.begin(), slice.pixels.end(), [&](int p) { return p >= 0 && p < slice.size * slice.size; }))
		throw std::invalid_argument("Missing field samples");

	mExact.reserve(slice.points.size());
	for (size_t i = 0; i < slice.points.size(); ++i)
	{
		// These examples have analytic solutions. Evaluate the reference
		// only after the solve, once per point, for every output format.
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
	const double count = static_cast<double>(mExact.size());
	mRMSE = std::sqrt(mRMSE / count);
	mStartsRMSE = std::sqrt(mStartsRMSE / count);
	mMeanError /= count;

	const auto estimate = std::minmax_element(result.values.begin(), result.values.end());
	const auto exact = std::minmax_element(mExact.begin(), mExact.end());
	mEstimateRange = {*estimate.first, *estimate.second};
	mSharedRange = {std::min(*estimate.first, *exact.first), std::max(*estimate.second, *exact.second)};
	mErrorScale = mMaxError;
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

void PDEImage::PrintStats() const
{
	if (mTime >= 0)
		std::cout << "Final time " << mTime << '\n';
	if (!mResult.startsOnly.empty())
		std::cout << "Starts-only RMSE " << mStartsRMSE << '\n';
	std::cout << "RMSE " << mRMSE << " | mean absolute error " << mMeanError
	          << " | max absolute error " << mMaxError << '\n'
	          << "Field range [" << mEstimateRange.low << ", " << mEstimateRange.high << "]\n";
}

std::vector<uint32_t> PDEImage::RenderField(View view) const
{
	// Compare on one scale in MiniFB. Keep the original estimate-only
	// normalization in exported bitmaps so earlier runs remain reproducible.
	const bool error = view == ABS_ERROR;
	const Range range = error ? Range{0, mErrorScale} :
	                    (view == BITMAP_IMAGE && mTime < 0 ? mEstimateRange : mSharedRange);
	std::vector<uint32_t> frame(mSlice.size * mSlice.size, 0xff000000u);
	for (size_t i = 0; i < mExact.size(); ++i)
	{
		double value = mResult.values[i];
		if (view == EXACT)
			value = mExact[i];
		else if (error)
			value = std::abs(value - mExact[i]);
		frame[mSlice.pixels[i]] = ColorMap{range.low, range.high, error}.ColorAt(value);
	}
	return frame;
}

void PDEImage::Save(const fs::path& prefix) const
{
	if (!prefix.parent_path().empty())
		fs::create_directories(prefix.parent_path());
	const auto csv = prefix.string() + ".csv", bmp = prefix.string() + ".bmp";
	const bool paired = !mResult.startsOnly.empty();
	std::ofstream out(csv);
	out << "col,row,x,y,z,exact,estimate,error" << (paired ? ",starts_only" : "")
	    << (mTime >= 0 ? ",time" : "") << '\n' << std::setprecision(17);
	for (size_t i = 0; i < mExact.size(); ++i)
	{
		const auto& p = mSlice.points[i];
		const double estimate = mResult.values[i];
		out << mSlice.pixels[i] % mSlice.size << ',' << mSlice.pixels[i] / mSlice.size << ','
		    << p.x << ',' << p.y << ',' << p.z << ',' << mExact[i] << ',' << estimate << ',' << estimate - mExact[i];
		if (paired)
			out << ',' << mResult.startsOnly[i];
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

Display::Source PDEImage::Preview(const std::string& title, const std::vector<PDEImage>& frames,
                                  const PDESolver::Options& options, unsigned workers)
{
	if (frames.empty()) throw std::invalid_argument("Missing PDE frames.");
	const auto& first = frames.front();
	Display::Source source;
	source.title = title;
	source.method = options.method == PDESolver::WALK_ON_PROBES ? "WoP" : "WoS";
	source.side = first.mSlice.size;
	source.samples = first.mSlice.points.size();
	source.probes = first.mResult.probes;
	source.workers = workers;
	source.walks = options.walks;
	source.seed = options.seed;
	source.maps[0] = source.maps[1] = ColorMap{first.mSharedRange.low, first.mSharedRange.high};
	source.maps[2] = ColorMap{0, first.mErrorScale, true};
	for (const auto& frame : frames)
		source.frames.push_back({frame.mTime, frame.mRMSE});
	source.render = [&frames](size_t i, Display::View view) {
		return frames.at(i).RenderField(static_cast<View>(view));
	};
	return source;
}

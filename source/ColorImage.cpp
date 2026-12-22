#include "ColorImage.h"
#include "PDEImage.h"
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>

namespace fs = std::filesystem;
namespace
{
// RGB error on displayed 8-bit pixels. Return a sum of three squared
// differences in [0,1] units, independent of the error map palette.
double Difference(uint32_t a, uint32_t b)
{
	double sum = 0;
	for (int k = 0; k <= 16; k += 8)
	{
		const int d = int((a >> k) & 255) - int((b >> k) & 255);
		sum += d * d;
	}
	return sum / (255 * 255);
}
} // namespace

void ColorImage::Score::Add(const Score& other)
{
	pixels += other.pixels;
	inputSquared += other.inputSquared;
	restoredSquared += other.restoredSquared;
}

double ColorImage::Score::RMSE() const
{
	return pixels ? std::sqrt(restoredSquared / (3 * pixels)) : 0;
}

std::string ColorImage::Score::PSNR() const
{
	if (!pixels) return "No foreground";
	const auto dB = [&](double squared) {
		if (!squared) return std::string("inf");
		std::ostringstream value;
		value << std::fixed << std::setprecision(2) << 10 * std::log10(3.0 * pixels / squared);
		return value.str();
	};
	return dB(inputSquared) + " -> " + dB(restoredSquared) + " dB";
}

ColorImage::ColorImage(const GaussianScene& scene, const GaussianDenoise::Result& colors,
                       bool synthetic, int size, unsigned workers)
    : mScene(scene), mColors(colors), mSynthetic(synthetic), mSize(size), mRenderer(scene, size, workers)
{
	if (scene.splats.size() != colors.input.size() || scene.splats.size() != colors.restored.size())
		throw std::invalid_argument("Incomplete Gaussian color solution.");
}

void ColorImage::SetCamera(const GaussianCamera& camera)
{
	mRenderer.SetCamera(camera);
	mInput = mRenderer.Render(mColors.input);
	mRestored = mRenderer.Render(mColors.restored);
	if (mSynthetic) mClean = mRenderer.RenderOriginal();
	const auto& target = mSynthetic ? mClean : mInput;
	const auto coverage = mRenderer.Coverage();
	mError.assign(coverage.size(), 0xff000000u);
	mScore = {};
	for (size_t i = 0; i < coverage.size(); ++i)
	{
		// The same visibility mask applies to all three images, including
		// dark surfaces. Background and nearly transparent tails are excluded.
		if (coverage[i] < 0.05f) continue;
		++mScore.pixels;
		mScore.inputSquared += Difference(mInput[i], target[i]);
		const double d = Difference(mRestored[i], target[i]);
		mScore.restoredSquared += d;
		mError[i] = ColorMap{0, 0.25, true}.ColorAt(std::sqrt(d / 3));
	}
}

Display::Source ColorImage::Preview(const GaussianCamera& camera, const PDESolver::Options& sampling, unsigned workers)
{
	Display::Source source;
	source.title = "Gaussian color restoration";
	source.method = "WoP";
	source.names = {"Input", "Restored", "RGB change", ""};
	source.maps[2] = ColorMap{0, 0.25, true};
	if (mSynthetic)
	{
		source.names = {"Noisy input", "Restored", "Clean reference", "Error"};
		source.maps[2].reset();
		source.maps[3] = ColorMap{0, 0.25, true};
		source.score = [this] { return mScore.PSNR(); };
		source.caption = [this](Display::View view) {
			if (!mScore.pixels) return std::string("NO FOREGROUND");
			if (view == Display::THIRD)
				return std::to_string(mScore.pixels) + " FOREGROUND PIXELS";
			const double sum = view == Display::FIRST ? mScore.inputSquared : mScore.restoredSquared;
			std::ostringstream out;
			out << "RGB RMSE   " << std::fixed << std::setprecision(5) << std::sqrt(sum / (3 * mScore.pixels));
			return out.str();
		};
	}
	else
	{
		source.scoreLabel = "RGB CHANGE";
		source.score = [this] {
			if (!mScore.pixels) return std::string("No foreground");
			std::ostringstream out;
			out << std::fixed << std::setprecision(5) << mScore.RMSE();
			return out.str();
		};
	}
	source.side = mSize;
	source.samples = mColors.active;
	source.probes = mColors.probes;
	source.workers = workers;
	source.walks = sampling.walks;
	source.seed = sampling.seed;
	source.frames.push_back({-1, mColors.implicitRMSE});
	source.render = [this](size_t, Display::View view) {
		if (view == Display::FIRST) return mInput;
		if (view == Display::SECOND) return mRestored;
		if (mSynthetic && view == Display::THIRD) return mClean;
		return mError;
	};
	source.camera = camera;
	source.setCamera = [this](Display::Camera pose) { SetCamera(pose); };
	return source;
}

void ColorImage::Save(const fs::path& prefix) const
{
	if (mRestored.empty()) throw std::logic_error("Set the camera before exporting the restored image.");
	if (!prefix.parent_path().empty()) fs::create_directories(prefix.parent_path());
	const auto csv = prefix.string() + ".csv", bmp = prefix.string() + ".bmp", ply = prefix.string() + ".ply";
	std::ofstream out(csv);
	out << "splat,x,y,z,input_r,input_g,input_b,restored_r,restored_g,restored_b"
	    << (mSynthetic ? ",clean_r,clean_g,clean_b" : "") << '\n' << std::setprecision(9);
	const auto writeRGB = [&](const Color& dc) {
		const auto rgb = Color(0.5f) + Gaussian::C0 * dc;
		out << ',' << rgb.r << ',' << rgb.g << ',' << rgb.b;
	};
	for (size_t i = 0; i < mScene.splats.size(); ++i)
	{
		const auto& g = mScene.splats[i];
		if (!g.Active()) continue;
		out << i << ',' << g.center.x << ',' << g.center.y << ',' << g.center.z;
		writeRGB(mColors.input[i]);
		writeRGB(mColors.restored[i]);
		if (mSynthetic) writeRGB(g.dc);
		out << '\n';
	}
	out.close();
	if (!out) throw std::runtime_error("Cannot write " + csv);
	PDEImage::SaveBitmap(bmp, mSize, mRestored);
	mScene.SavePLY(ply, mColors.restored);
	std::cout << "Samples  " << fs::absolute(csv).string() << '\n'
	          << "Image    " << fs::absolute(bmp).string() << '\n'
	          << "Splats   " << fs::absolute(ply).string() << '\n';
}

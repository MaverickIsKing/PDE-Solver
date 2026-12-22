#include "ComparisonImage.h"
#include "GaussianRenderer.h"
#include "PDEImage.h"
#include "PDEThreads.h"
#include <chrono>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>

namespace
{
constexpr int SIDE = GaussianCapture::SIZE;
std::string Number(double value, int precision = 3)
{
	std::ostringstream out;
	out << std::fixed << std::setprecision(precision) << value;
	return out.str();
}
} // namespace

ComparisonImage::ComparisonImage(const GaussianScene& scene, const GaussianDenoise::Result& colors,
                                 const std::vector<GaussianCapture::View>& targets, bool photos, unsigned workers)
    : mScene(scene), mColors(colors), mPhotos(photos)
{
	if (targets.empty() || targets.size() > 10)
		throw std::invalid_argument("Use one to ten comparison cameras.");
	GaussianRenderer renderer(scene, SIDE, workers);
	mTotal.id = "pooled";
	for (const auto& target : targets)
	{
		if (target.rgb.size() != SIDE * SIDE)
			throw std::invalid_argument("Reference image does not match the calibrated camera.");
		auto& row = mViews.emplace_back();
		row.id = target.id;
		const auto start = std::chrono::steady_clock::now();
		renderer.SetProjection(target.camera);
		row.pixels[ORIGINAL] = renderer.RenderOriginal();
		mRenderSeconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
		const auto coverage = renderer.Coverage();
		row.pixels[WOP] = renderer.Render(colors.restored);
		row.pixels[PCG] = renderer.Render(colors.reference);
		auto& reference = row.pixels[TARGET];
		reference.reserve(target.rgb.size());
		for (const auto& c : target.rgb) reference.push_back(GaussianRenderer::Pack(c));
		PDEThreads::Run(4, workers, [&](size_t column) {
			if (column == TARGET) return;
			row.scores[column] = ImageScore::Compare(row.pixels[column], reference, coverage, SIDE);
			mTotal.scores[column].Add(row.scores[column]);
		});
	}
}

void ComparisonImage::Print() const
{
	std::cout << "Original render " << Number(1000 * mRenderSeconds / mViews.size())
	          << " ms/view including projection and compositing\n";
	std::cout << "Foreground PSNR (dB) / SSIM     Original 3DGS          PCG                  WoP\n";
	const auto write = [&](const Row& row) {
		std::cout << "  " << std::left << std::setw(28) << row.id << std::right;
		for (auto column : {ORIGINAL, PCG, WOP})
		{
			const auto& score = row.scores[column];
			std::cout << std::setw(8) << Number(score.PSNR(), 5) << " / " << Number(score.SSIM(), 6) << "  ";
		}
		std::cout << '\n';
	};
	size_t wins = 0;
	for (const auto& view : mViews)
	{
		write(view);
		if (view.scores[WOP].PSNR() > view.scores[ORIGINAL].PSNR()) ++wins;
	}
	write(mTotal);
	const auto& s = mTotal.scores;
	std::cout << "WoP minus original " << Number(s[WOP].PSNR() - s[ORIGINAL].PSNR(), 4)
	          << " dB | SSIM change " << Number(s[WOP].SSIM() - s[ORIGINAL].SSIM(), 6)
	          << " | higher foreground PSNR in " << wins << "/" << mViews.size() << " views\n"
	          << "WoP minus PCG " << Number(s[WOP].PSNR() - s[PCG].PSNR(), 6)
	          << " dB | splat RGB RMSE " << mColors.implicitRMSE << '\n'
	          << "Full-frame PSNR (original / PCG / WoP) " << Number(s[ORIGINAL].PSNR(true))
	          << " / " << Number(s[PCG].PSNR(true)) << " / " << Number(s[WOP].PSNR(true)) << " dB\n";
}

Display::Source ComparisonImage::Preview(const PDESolver::Options& sampling, unsigned workers) const
{
	Display::Source source;
	source.title = mPhotos ? "Socket block" : "Propeller plane";
	source.method = mColors.sweeps ? "WoP + " + std::to_string(mColors.sweeps) + " sweeps" : "WoP";
	source.names = {"Original 3DGS", "Walk on Probes", mPhotos ? "Held-out photo" : "Ray reference", "PCG"};
	source.side = SIDE;
	source.samples = mColors.active;
	source.probes = mColors.probes;
	source.workers = workers;
	source.walks = sampling.walks;
	source.seed = sampling.seed;
	for (const auto& row : mViews)
	{
		source.frames.push_back({double(source.frames.size()), mColors.implicitRMSE});
		source.cameras.push_back(row.id);
	}
	source.score = [this](size_t index) {
		const auto& s = mViews.at(index).scores;
		return Number(s[ORIGINAL].PSNR()) + " -> " + Number(s[WOP].PSNR()) + " dB";
	};
	source.caption = [this](size_t index, Display::View view) {
		const auto& s = mViews.at(index).scores;
		if (view == Display::THIRD) return std::to_string(s[ORIGINAL].foreground) + " FOREGROUND PIXELS";
		const auto& score = s.at(view - 1);
		return "PSNR  " + Number(score.PSNR()) + " dB     SSIM  " + Number(score.SSIM(), 5);
	};
	source.render = [this](size_t index, Display::View view) {
		return mViews.at(index).pixels.at(view - 1);
	};
	return source;
}

void ComparisonImage::Save(const std::filesystem::path& prefix) const
{
	namespace fs = std::filesystem;
	if (!prefix.parent_path().empty()) fs::create_directories(prefix.parent_path());
	const auto csv = prefix.string() + ".csv", bmp = prefix.string() + ".bmp", ply = prefix.string() + ".ply";
	std::ofstream out(csv);
	out << "view,method,foreground_pixels,foreground_psnr_db,foreground_ssim,full_psnr_db\n" << std::setprecision(12);
	const auto write = [&](const Row& row) {
		for (auto column : {ORIGINAL, PCG, WOP})
		{
			const auto& s = row.scores[column];
			out << row.id << ',' << (column == ORIGINAL ? "3DGS" : column == PCG ? "PCG" : "WoP")
			    << ',' << s.foreground << ',' << s.PSNR() << ',' << s.SSIM() << ',' << s.PSNR(true) << '\n';
		}
	};
	const int width = 4 * SIDE, height = int(mViews.size()) * SIDE;
	Canvas sheet(width, height);
	for (size_t i = 0; i < mViews.size(); ++i)
	{
		const auto& row = mViews[i];
		write(row);
		int x = 0;
		for (auto column : {ORIGINAL, PCG, WOP, TARGET})
		{
			sheet.Image(x, int(i) * SIDE, SIDE, row.pixels[column], SIDE, false);
			x += SIDE;
		}
	}
	write(mTotal);
	out.close();
	if (!out) throw std::runtime_error("Cannot write " + csv);
	PDEImage::SaveBitmap(bmp, width, height, sheet.Pixels());
	mScene.SavePLY(ply, mColors.restored);
	std::cout << "Scores  " << fs::absolute(csv).string() << "\nViews   " << fs::absolute(bmp).string()
	          << " (original, PCG, WoP, reference)\nSplats  " << fs::absolute(ply).string() << '\n';
}

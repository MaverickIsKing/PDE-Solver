#include "GaussianImage.h"
#include "PDEImage.h"
#include <fstream>
#include <iomanip>
#include <stdexcept>

namespace fs = std::filesystem;

GaussianImage::GaussianImage(const GaussianScene& scene, const GaussianField& field, int size, unsigned workers)
    : mScene(scene), mField(field), mSize(size), mRenderer(scene, size, workers)
{
	if (field.frames.empty() || field.active.empty() ||
	    (!field.startsOnly.empty() && field.startsOnly.size() != field.active.size()))
		throw std::invalid_argument("No Gaussian field to display.");
	for (auto id : field.active)
		if (id >= scene.splats.size())
			throw std::invalid_argument("Invalid Gaussian field index.");
	for (const auto& frame : field.frames)
		if (frame.estimate.size() != field.active.size() || frame.reference.size() != field.active.size())
			throw std::invalid_argument("Incomplete Gaussian field.");
}

std::vector<Color> GaussianImage::Colors(size_t index, View view) const
{
	const auto& frame = mField.frames.at(index);
	const bool error = view == ABS_ERROR;
	std::vector<Color> dc;
	dc.reserve(mScene.splats.size());
	for (const auto& g : mScene.splats)
		dc.push_back(error ? Color(-0.5f / Gaussian::C0) : g.dc);

	for (size_t i = 0; i < mField.active.size(); ++i)
	{
		const uint32_t id = mField.active[i];
		const double u = frame.estimate[i], ref = frame.reference[i];
		const double value = error ? std::abs(u - ref) : (view == REFERENCE ? ref : u);
		const double low = error ? 0 : mField.low, high = error ? mField.maxError : mField.high;
		// A fixed square-root scale reveals the diffusion front as it cools.
		const uint32_t pixel = ColorMap{low, high, error, error || frame.time >= 0}.ColorAt(value);
		Color rgb = Color((pixel >> 16) & 255, (pixel >> 8) & 255, pixel & 255) / 255.0f;
		// Keep some of the original luminance for 3D shape cues. Apply
		// the same transfer to both fields, never to the numerical samples.
		const auto base = mScene.splats[id].BaseColor();
		const float light = std::clamp(glm::dot(base, Color(0.2126f, 0.7152f, 0.0722f)), 0.0f, 1.0f);
		rgb *= 0.58f + 0.46f * light;
		dc[id] = (rgb - Color(0.5f)) / Gaussian::C0;
	}
	return dc;
}

std::vector<uint32_t> GaussianImage::Render(size_t index, View view) const
{
	if (view == ORIGINAL)
		return mRenderer.RenderOriginal();
	return mRenderer.Render(Colors(index, view), view != ABS_ERROR);
}

void GaussianImage::Save(const fs::path& prefix) const
{
	if (!prefix.parent_path().empty())
		fs::create_directories(prefix.parent_path());
	const auto csv = prefix.string() + ".csv", bmp = prefix.string() + ".bmp", ply = prefix.string() + ".ply";
	const auto& end = mField.frames.back();
	const bool heat = end.time >= 0;
	const auto dc = Colors(mField.frames.size() - 1, ESTIMATE);
	const auto pixels = mRenderer.Render(dc);
	std::ofstream out(csv);
	out << "splat,x,y,z," << (heat ? "implicit" : "exact") << ",estimate,error"
	    << (mField.startsOnly.empty() ? "" : ",starts_only") << (heat ? ",time" : "") << '\n' << std::setprecision(17);
	for (size_t i = 0; i < mField.active.size(); ++i)
	{
		const auto id = mField.active[i];
		const auto& p = mScene.splats[id].center;
		out << id << ',' << p.x << ',' << p.y << ',' << p.z << ',' << end.reference[i] << ','
		    << end.estimate[i] << ',' << end.estimate[i] - end.reference[i];
		if (!mField.startsOnly.empty())
			out << ',' << mField.startsOnly[i];
		if (heat)
			out << ',' << end.time;
		out << '\n';
	}
	out.close();
	if (!out)
		throw std::runtime_error("Cannot write " + csv);
	PDEImage::SaveBitmap(bmp, mSize, pixels);
	mScene.SavePLY(ply, dc);
	std::cout << "Samples  " << fs::absolute(csv).string() << '\n'
	          << "Image    " << fs::absolute(bmp).string() << '\n'
	          << "Splats   " << fs::absolute(ply).string() << '\n';
}

Display::Source GaussianImage::Preview(const std::string& title, const GaussianCamera& camera,
                                       const PDESolver::Options& options, unsigned workers)
{
	const bool heat = mField.frames.front().time >= 0;
	Display::Source source;
	source.title = title;
	source.method = options.method == PDESolver::WALK_ON_PROBES ? "WoP" : "WoS";
	if (heat) source.names[1] = "Implicit Euler";
	source.names[3] = "Original";
	source.caption = [](size_t, Display::View) { return std::string("ORIGINAL SPLAT COLORS"); };
	source.side = mSize;
	source.samples = mField.active.size();
	source.probes = mField.probes;
	source.workers = workers;
	source.walks = options.walks;
	source.seed = options.seed;
	source.maps[0] = source.maps[1] = ColorMap{mField.low, mField.high, false, heat};
	source.maps[2] = ColorMap{0, mField.maxError, true, true};
	for (const auto& frame : mField.frames)
		source.frames.push_back({frame.time, frame.rmse});
	source.render = [this](size_t i, Display::View view) { return Render(i, static_cast<View>(view)); };
	source.camera = camera;
	source.setCamera = [this](Display::Camera pose) { SetCamera(pose); };
	return source;
}

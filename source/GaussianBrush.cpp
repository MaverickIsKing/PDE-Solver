#include "GaussianBrush.h"
#include <chrono>
#include <iomanip>
#include <sstream>
#include <stdexcept>

GaussianBrush::GaussianBrush(const GaussianScene& scene, const std::vector<double>& confidence, unsigned workers)
    : mScene(scene), mWorkers(workers), mGraph(scene, workers, GaussianGraph::Guidance::RESTORATION, confidence),
      mRenderer(scene, BrushStroke::SIDE, workers), mRowForSplat(scene.splats.size()), mBins(COUNT * COUNT),
      mDelta(mGraph.GetNodes().size(), Vector3d(0))
{
	// The graph packs active rows in spatial order. The renderer and the
	// file keep the original ordering, including inactive splats.
	for (size_t i = 0; i < mDelta.size(); ++i)
		mRowForSplat[mGraph.GetNodes()[i].splat] = uint32_t(i);
	mColors.reserve(scene.splats.size());
	for (const auto& splat : scene.splats) mColors.push_back(splat.dc);
}

void GaussianBrush::SetCamera(const GaussianCamera& camera)
{
	ClearSelection();
	mRenderer.SetCamera(camera);
	for (auto& bin : mBins) bin.clear();
	for (auto p : mRenderer.PrepareEditing(mColors))
		mBins[(p.y / BIN) * COUNT + p.x / BIN].push_back(p);
	mOriginal = mRenderer.RenderOriginal();
	mEdited = Changed() ? mRenderer.Render(mColors) : mOriginal;
	mNewStroke = true;
}

void GaussianBrush::ClearSelection()
{
	for (auto row : mRows) mDelta[row] = Vector3d(0);
	mRows.clear();
	mMilliseconds = 0;
}

// Undo is bounded, so a non-empty history is not a reliable dirty flag.
void GaussianBrush::SetColor(uint32_t id, Color dc)
{
	const auto original = mScene.splats[id].dc;
	if (mColors[id] != original) --mChanged;
	if (dc != original) ++mChanged;
	mColors[id] = dc;
}

void GaussianBrush::Select(const BrushStroke& s)
{
	const auto valid = [](int x) { return x >= 0 && x < BrushStroke::SIDE; };
	if (mOriginal.empty() || !valid(s.x0) || !valid(s.x) || !valid(s.y0) || !valid(s.y) ||
	    s.radius < 1 || s.radius > BrushStroke::MAX_RADIUS)
		throw std::invalid_argument("Set the camera and use a brush inside the image.");
	if (s.begin) mNewStroke = true;
	// Clear only the previous source. A pointer event never scans all
	// graph rows to initialize the next right-hand side.
	ClearSelection();

	const Vector3d ink = Vector3d((s.color >> 16) & 255, (s.color >> 8) & 255, s.color & 255) / 255.0;
	const glm::dvec2 a(s.x0, s.y0), d = glm::dvec2(s.x, s.y) - a;
	const double length2 = glm::dot(d, d);
	const auto bin = [](int p) { return std::clamp(p / BIN, 0, COUNT - 1); };
	// Distance to the entire segment keeps fast drags continuous even
	// when the OS coalesces several pointer movements into one event.
	for (int y = bin(std::min(s.y, s.y0) - s.radius); y <= bin(std::max(s.y, s.y0) + s.radius); ++y)
		for (int x = bin(std::min(s.x, s.x0) - s.radius); x <= bin(std::max(s.x, s.x0) + s.radius); ++x)
			for (auto p : mBins[y * COUNT + x])
			{
				const auto v = glm::dvec2(p.x, p.y) - a;
				const double t = length2 ? std::clamp(glm::dot(v, d) / length2, 0.0, 1.0) : 0;
				const double r = glm::length(v - t * d) / s.radius;
				if (r >= 1) continue;
				const auto row = mRowForSplat[p.id];
				const Vector3d base(mScene.splats[p.id].BaseColor());
				const Vector3d current(Color(0.5f) + Gaussian::C0 * mColors[p.id]);
				// Retain surface shading as the hue changes. Fade the outer
				// third of the source and diffuse the color change, not the texture.
				const double luma = glm::dot(base, Vector3d(0.2126, 0.7152, 0.0722));
				const auto target = ink * std::clamp(0.28 + luma, 0.28, 1.0);
				mDelta[row] = (1 - glm::smoothstep(0.65, 1.0, r)) * (target - current);
				mRows.push_back(row);
			}
}

bool GaussianBrush::Paint(const BrushStroke& stroke, const PDESolver::Options& sampling)
{
	Select(stroke);
	if (mRows.empty()) return false;
	const auto start = std::chrono::steady_clock::now();
	const auto result = mGraph.QueryRGB(mDelta, STRENGTH, sampling, mRows, mWorkers);
	mMilliseconds = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();

	// A single undo covers the entire drag, even across overlapping dabs.
	if (mNewStroke)
	{
		if (mHistory.size() == 16) mHistory.pop_front();
		mHistory.emplace_back();
		mNewStroke = false;
	}
	std::vector<uint32_t> changed;
	changed.reserve(mRows.size());
	for (size_t i = 0; i < mRows.size(); ++i)
	{
		const auto id = mGraph.GetNodes()[mRows[i]].splat;
		changed.push_back(id);
		mHistory.back().emplace(id, mColors[id]);
		const auto rgb = Vector3d(Color(0.5f) + Gaussian::C0 * mColors[id]) + result.estimate[i];
		SetColor(id, (Color(glm::clamp(rgb, 0.0, 1.0)) - Color(0.5f)) / Gaussian::C0);
	}
	mRenderer.Repaint(mColors, changed, mEdited);
	return true;
}

bool GaussianBrush::Undo()
{
	if (mHistory.empty()) return false;
	std::vector<uint32_t> changed;
	for (const auto& [id, dc] : mHistory.back())
	{
		changed.push_back(id);
		SetColor(id, dc);
	}
	mHistory.pop_back();
	mNewStroke = true;
	ClearSelection();
	mRenderer.Repaint(mColors, changed, mEdited);
	return true;
}

Display::Source GaussianBrush::Preview(const GaussianCamera& camera, const PDESolver::Options& sampling)
{
	SetCamera(camera);
	Display::Source source;
	source.title = "Local color edit";
	source.method = "WoP";
	source.names = {"Original", "Edited", "", ""};
	source.side = BrushStroke::SIDE;
	source.camera = camera;
	source.samples = mDelta.size();
	source.workers = mWorkers;
	source.walks = sampling.walks;
	source.frames = {{-1, 0}};
	source.render = [this](size_t, Display::View view) { return view == Display::FIRST ? mOriginal : mEdited; };
	source.setCamera = [this](Display::Camera c) { SetCamera(c); };
	source.paint = [this, sampling](const BrushStroke& s) { return Paint(s, sampling); };
	source.undo = [this]() { return Undo(); };
	source.score = [this](size_t) {
		if (mRows.empty()) return std::string("Ready");
		std::ostringstream out;
		out << mRows.size() << " splats     " << std::fixed << std::setprecision(2) << mMilliseconds << " ms solve";
		return out.str();
	};
	return source;
}

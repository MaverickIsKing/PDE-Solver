#include "GaussianBrush.h"
#include <chrono>

GaussianBrush::GaussianBrush(const GaussianScene& scene, const std::vector<double>& confidence, unsigned workers)
    : mScene(scene), mWorkers(workers), mGraph(scene, confidence), mSolver(mGraph),
      mRenderer(scene, BrushStroke::SIDE, workers), mBins(COUNT * COUNT)
{
	mColors.reserve(scene.splats.size());
	for (const auto& splat : scene.splats) mColors.push_back(splat.dc);
}

void GaussianBrush::SetCamera(const GaussianCamera& camera, bool mirror)
{
	ClearSelection();
	mRenderer.SetCamera(camera, mirror);
	mOriginal = mRenderer.RenderOriginal();
	mRenderer.PrepareEditing(mColors, mGraph.Erased());
	mEdited = Changed() ? mRenderer.Render(mColors) : mOriginal;
	UpdatePicks(false);
	mNewStroke = true;
}

void GaussianBrush::UpdatePicks(bool through)
{
	mPicks = mRenderer.VisibleSplats(through);
	for (auto& bin : mBins) bin.clear();
	for (size_t i = 0; i < mPicks.size(); ++i)
	{
		const auto& p = mPicks[i];
		mBins[(p.y / BIN) * COUNT + p.x / BIN].push_back(uint32_t(i));
	}
	mPicksDirty = false;
	mThrough = through;
}

void GaussianBrush::ClearSelection()
{
	mRows.clear();
	mDelta.clear();
	mResult = {};
	mMilliseconds = 0;
}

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
	if (s.begin || mHistory.empty() || mHistory.back().erase != s.erase) mNewStroke = true;
	// Freeze the visible layer throughout one drag. An overlapping mouse
	// event must not accidentally drill through a newly exposed surface.
	const bool through = s.erase && s.through;
	if (mThrough != through || (mNewStroke && mPicksDirty)) UpdatePicks(through);
	ClearSelection();

	const Vector3d ink = Vector3d((s.color >> 16) & 255, (s.color >> 8) & 255, s.color & 255) / 255.0;
	const glm::dvec2 a(s.x0, s.y0), d = glm::dvec2(s.x, s.y) - a;
	const double length2 = glm::dot(d, d);
	const auto bin = [](int p) { return std::clamp(p / BIN, 0, COUNT - 1); };
	// Distance to the entire segment keeps fast drags continuous even
	// when the OS coalesces several pointer movements into one event.
	for (int y = bin(std::min(s.y, s.y0) - s.radius); y <= bin(std::max(s.y, s.y0) + s.radius); ++y)
		for (int x = bin(std::min(s.x, s.x0) - s.radius); x <= bin(std::max(s.x, s.x0) + s.radius); ++x)
			for (auto index : mBins[y * COUNT + x])
			{
				const auto& p = mPicks[index];
				if (mGraph.Erased()[p.id]) continue;
				const auto v = glm::dvec2(p.x, p.y) - a;
				const double t = length2 ? std::clamp(glm::dot(v, d) / length2, 0.0, 1.0) : 0;
				const double r = glm::length(v - t * d) / s.radius;
				if (r >= 1) continue;
				mRows.push_back(p.id);
				if (s.erase) continue;
				const Vector3d base(mScene.splats[p.id].BaseColor());
				const Vector3d current(Color(0.5f) + Gaussian::C0 * mColors[p.id]);
				// Retain surface shading as the hue changes. Fade the outer
				// third of the source and diffuse only the color change.
				const double luma = glm::dot(base, Vector3d(0.2126, 0.7152, 0.0722));
				const auto target = ink * std::clamp(0.28 + luma, 0.28, 1.0);
				mDelta.push_back((1 - glm::smoothstep(0.65, 1.0, r)) * (target - current));
			}
}

bool GaussianBrush::Paint(const BrushStroke& stroke, const GaussianRGB::Options& sampling)
{
	Select(stroke);
	if (mRows.empty()) return false;
	if (!stroke.erase)
	{
		const auto start = std::chrono::steady_clock::now();
		mSampling = sampling;
		mResult = mSolver.Query(mRows, mDelta, sampling, mWorkers);
		mMilliseconds = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
	}

	// Keep the first state of each splat in a drag, even if two dabs overlap.
	if (mNewStroke)
	{
		if (mHistory.size() == 16) mHistory.pop_front();
		mHistory.push_back({stroke.erase, {}});
		mNewStroke = false;
	}
	for (size_t i = 0; i < mRows.size(); ++i)
	{
		const auto id = mRows[i];
		mHistory.back().before.emplace(id, mColors[id]);
		if (stroke.erase) continue;
		const auto rgb = Vector3d(Color(0.5f) + Gaussian::C0 * mColors[id]) + mResult.delta[i];
		SetColor(id, (Color(glm::clamp(rgb, 0.0, 1.0)) - Color(0.5f)) / Gaussian::C0);
	}
	if (stroke.erase)
	{
		mGraph.SetErased(mRows, true);
		mRemoved += mRows.size();
		mPicksDirty = true;
	}
	mRenderer.Repaint(mColors, mGraph.Erased(), mRows, mEdited);
	return true;
}

bool GaussianBrush::Undo()
{
	if (mHistory.empty()) return false;
	const auto& change = mHistory.back();
	std::vector<uint32_t> ids;
	ids.reserve(change.before.size());
	for (const auto& [id, dc] : change.before)
	{
		ids.push_back(id);
		SetColor(id, dc);
	}
	if (change.erase)
	{
		mGraph.SetErased(ids, false);
		mRemoved -= ids.size();
		mPicksDirty = true;
	}
	mHistory.pop_back();
	mNewStroke = true;
	ClearSelection();
	mRenderer.Repaint(mColors, mGraph.Erased(), ids, mEdited);
	return true;
}

GaussianSharing::Usage GaussianBrush::Inspect() const
{
	if (!mResult.paths) return {};
	// Replay the last dab with the same inputs. The regular painting path
	// neither stores the trajectories nor pays for the recipient audit.
	GaussianRGB::Routes routes;
	const auto replay = mSolver.Query(mRows, mDelta, mSampling, mWorkers, GaussianRGB::Method::Shared, &routes);
	if (replay.delta != mResult.delta) throw std::logic_error("The path replay changed the estimate.");
	return GaussianSharing::Recipients(mGraph, mRows, routes, mSampling.walks);
}

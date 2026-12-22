#pragma once
#include "GaussianScene.h"
#include "OrbitCamera.h"

using GaussianCamera = OrbitCamera;

class GaussianRenderer
{
public:
	GaussianRenderer(const GaussianScene& scene, int size, unsigned workers);
	void SetCamera(const GaussianCamera& camera);
	// One DC coefficient per splat. Suppress the view-dependent term for error maps.
	std::vector<uint32_t> Render(const std::vector<Color>& dc, bool directional = true) const;
	std::vector<uint32_t> RenderOriginal() const;
	// Color-independent projected opacity for foreground-only image scores.
	std::vector<float> Coverage() const;

private:
	static constexpr int TILE = 16;
	struct Projected
	{
		uint32_t id;
		int x0, x1, y0, y1;
		double x, y, depth, a, b, c, cutoff;
	};
	struct Contribution
	{
		uint32_t id;
		float weight;
		uint16_t pixel;
	};
	const GaussianScene& mScene;
	int mSize, mTiles;
	unsigned mWorkers;
	GaussianScene::Bounds mBounds;
	std::vector<Color> mDirectional;
	struct Tile
	{
		std::vector<uint32_t> splats;
		std::vector<Contribution> hits;
		bool scanAll = false;
	};
	std::vector<Projected> mProjected;
	std::vector<Tile> mVisibility;
	template <class Visit> bool ForEachHit(size_t tile, Visit visit) const;
};

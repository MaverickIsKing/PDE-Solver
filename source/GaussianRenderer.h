#pragma once
#include "GaussianScene.h"
#include "Camera.h"
#include "OrbitCamera.h"

using GaussianCamera = OrbitCamera;

class GaussianRenderer
{
public:
	GaussianRenderer(const GaussianScene& scene, int size, unsigned workers);
	static uint32_t Pack(const Color& rgb);
	void SetCamera(const GaussianCamera& camera);
	void SetProjection(const Camera& camera);
	// A^T (photo - A rgb) and A^T 1 for the current fixed footprint matrix A.
	std::vector<Vector4f> BackProject(const std::vector<Color>& photo, const std::vector<Color>& rgb) const;
	// One DC coefficient per splat. Suppress the view-dependent term for error maps.
	std::vector<uint32_t> Render(const std::vector<Color>& dc, bool directional = true) const;
	std::vector<uint32_t> RenderOriginal() const;
	// Locate each visible Gaussian at its strongest compositing contribution.
	struct Pick { uint32_t id; int x, y; };
	std::vector<Pick> PrepareEditing(const std::vector<Color>& dc);
	// The footprint can span tiles beyond the brush. Recompose all of them.
	void Repaint(const std::vector<Color>& dc, const std::vector<uint32_t>& changed, std::vector<uint32_t>& pixels);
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
	Camera mCamera;
	std::vector<Color> mDirectional;
	struct Tile
	{
		std::vector<uint32_t> splats;
		std::vector<Contribution> hits;
		bool scanAll = false;
	};
	// Allocated only for the brush, and invalidated on a camera change.
	std::vector<Vector4i> mTileBounds;
	std::vector<Color> mEditColors;
	std::vector<Projected> mProjected;
	std::vector<Tile> mVisibility;
	Color ProjectColor(size_t id, Color dc, bool directional) const;
	void RenderTile(size_t tile, const std::vector<Color>& colors, std::vector<uint32_t>& pixels) const;
	template <class Visit> bool ForEachHit(size_t tile, Visit visit) const;
};

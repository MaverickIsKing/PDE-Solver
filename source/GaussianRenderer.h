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
	void SetCamera(const GaussianCamera& camera, bool mirror = false);
	std::vector<uint32_t> Render(const std::vector<Color>& dc) const;
	std::vector<uint32_t> RenderOriginal() const;
	std::vector<float> Coverage() const;
	size_t ProjectedCount() const { return mProjected.size(); }

	struct Pick { uint32_t id; int x, y; };
	std::vector<Pick> VisibleSplats(bool through = false) const;
	void PrepareEditing(const std::vector<Color>& dc, const std::vector<uint8_t>& erased);
	// A large Gaussian or a mirror can affect tiles far beyond the brush.
	void Repaint(const std::vector<Color>& dc, const std::vector<uint8_t>& erased,
	             const std::vector<uint32_t>& changed, std::vector<uint32_t>& pixels);

private:
	static constexpr int TILE = 16;
	struct Projected
	{
		uint32_t id;
		int x0, x1, y0, y1;
		double x, y, depth, a, b, c, cutoff;
	};
	struct Contribution { uint32_t id; float weight; uint16_t pixel; };
	struct Tile
	{
		std::vector<uint32_t> splats;
		std::vector<Contribution> hits;
		bool scanAll = false, cached = false;
	};
	struct TileBox { uint8_t x0 = 1, x1 = 0, y0 = 1, y1 = 0; };
	const GaussianScene& mScene;
	int mSize, mTiles;
	unsigned mWorkers;
	GaussianScene::Bounds mBounds;
	Camera mCamera;
	size_t mLayers = 1;
	std::vector<uint8_t> mErased;
	std::vector<Color> mDirectional, mEditColors;
	std::vector<TileBox> mTileBounds;
	std::vector<Projected> mProjected;
	std::vector<Tile> mVisibility;

	void Project(const Camera& projection, uint32_t offset);
	void Bin();
	void CacheTile(size_t tile);
	template <class Visit> bool ForEachHit(size_t tile, Visit visit) const;
	Color ProjectColor(size_t id, Color dc) const;
	std::vector<Color> ProjectColors(const std::vector<Color>& dc) const;
	void RenderTile(size_t tile, const std::vector<Color>& colors, std::vector<uint32_t>& pixels) const;
};

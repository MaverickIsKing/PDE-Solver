#include "GaussianRenderer.h"
#include "PDEThreads.h"
#include <array>
#include <stdexcept>

uint32_t GaussianRenderer::Pack(const Color& rgb)
{
	const auto byte = [](float c) { return uint32_t(255 * std::clamp(c, 0.0f, 1.0f) + 0.5f); };
	return 0xff000000u | (byte(rgb.r) << 16) | (byte(rgb.g) << 8) | byte(rgb.b);
}

GaussianRenderer::GaussianRenderer(const GaussianScene& scene, int size, unsigned workers)
    : mScene(scene), mSize(size), mWorkers(workers), mBounds(scene.GetBounds())
{
	if (size < 1 || size > 2048 || !workers)
		throw std::invalid_argument("Invalid splat image size or worker count.");
	mTiles = (size + TILE - 1) / TILE;
}

void GaussianRenderer::SetCamera(const GaussianCamera& camera, bool mirror)
{
	if (!std::isfinite(camera.yaw) || !std::isfinite(camera.pitch) || std::abs(camera.pitch) >= 90 ||
	    !std::isfinite(camera.zoom) || camera.zoom <= 0 || camera.up < -3 || camera.up > 3 || !camera.up)
		throw std::invalid_argument("Invalid camera rotation or zoom.");
	const double yaw = glm::radians(camera.yaw), pitch = glm::radians(mirror ? std::max(3.0, camera.pitch) : camera.pitch);
	Vector3d up(0);
	up[std::abs(camera.up) - 1] = camera.up > 0 ? 1 : -1;
	const Vector3d axis = up.x == 0 ? Vector3d(1, 0, 0) : Vector3d(0, 0, 1);
	const auto radial = std::cos(yaw) * axis + std::sin(yaw) * glm::cross(axis, up);
	const auto offset = std::cos(pitch) * radial + std::sin(pitch) * up;
	Vector3d target = mBounds.center;
	double distance = 3.75 * mBounds.radius / camera.zoom;
	if (mirror)
	{
		// Use a fixed floor under the unedited model. A planar reflector
		// can be evaluated with a virtual camera, even for hidden surfaces.
		double floor = DBL_MAX;
		for (const auto& g : mScene.splats)
			if (g.Active()) floor = std::min(floor, glm::dot(up, Vector3d(g.center)));
		const double height = glm::dot(target, up) - floor + 0.04 * mBounds.radius;
		target -= up * height;
		distance *= 1.05 + 0.75 * height / mBounds.radius;
	}
	mCamera.Initialize(target + distance * offset, target, up, glm::radians(40.0),
	                   1e-4 * mBounds.radius, 1e6 * mBounds.radius, mSize, mSize);

	mLayers = mirror ? 2 : 1;
	mErased.assign(mScene.splats.size(), 0);
	mVisibility.clear();
	mProjected.clear();
	mEditColors.clear();
	mTileBounds.assign(mLayers * mScene.splats.size(), {});
	if (!mScene.harmonics.empty()) mDirectional.resize(mTileBounds.size());
	Project(mCamera, 0);
	if (mirror) Project(mCamera.Reflected(target, up), uint32_t(mScene.splats.size()));
	Bin();
}

void GaussianRenderer::Project(const Camera& projection, uint32_t offset)
{
	const auto& eye = projection.GetPosition();
	const auto first = mProjected.size();
	const auto bound = [&](double x) { return int(std::clamp(x, 0.0, double(mSize))); };
	for (size_t i = 0; i < mScene.splats.size(); ++i)
	{
		const auto& g = mScene.splats[i];
		Vector3d pixel, dx, dy;
		if (g.opacity <= 1.0 / 255 || !projection.Project(g.center, pixel, dx, dy))
			continue;
		const double x = pixel.x, y = pixel.y, depth = pixel.z;
		// Project the full rotated covariance with the camera Jacobian
		// and add a subpixel low-pass filter.
		const Matrix3x3d sigma = g.Covariance();
		const double xx = glm::dot(dx, sigma * dx) + 0.3;
		const double yy = glm::dot(dy, sigma * dy) + 0.3;
		const double xy = glm::dot(dx, sigma * dy);
		const double det = xx * yy - xy * xy;
		if (!(det > 0) || !std::isfinite(det))
			throw std::runtime_error("Singular projected covariance. Check the Gaussian scales.");
		const double cutoff = 2 * std::log(255.0 * g.opacity);
		const double rx = std::sqrt(cutoff * xx), ry = std::sqrt(cutoff * yy);
		const int x0 = bound(x - rx), x1 = bound(std::ceil(x + rx));
		const int y0 = bound(y - ry), y1 = bound(std::ceil(y + ry));
		if (x0 >= x1 || y0 >= y1)
			continue;
		const auto id = offset + uint32_t(i);
		mTileBounds[id] = {uint8_t(x0 / TILE), uint8_t((x1 - 1) / TILE),
		                   uint8_t(y0 / TILE), uint8_t((y1 - 1) / TILE)};
		if (!mDirectional.empty())
			mDirectional[id] = mScene.DirectionalColor(i, Vector3f(glm::normalize(Vector3d(g.center) - eye)));
		// Avoid a large vector doubling and a second full-size allocation
		// when millions of Gaussians actually land in the image.
		if (mProjected.size() == 1048576) mProjected.reserve(mTileBounds.size());
		mProjected.push_back({id, x0, x1, y0, y1, x, y, depth, yy / det, -xy / det, xx / det, cutoff});
	}
	// Direct splats always precede the floor. Sort each layer in its own
	// camera depth order, with repeatable ties and no second scene copy.
	std::sort(mProjected.begin() + first, mProjected.end(), [](const Projected& a, const Projected& b) {
		return a.depth == b.depth ? a.id < b.id : a.depth < b.depth;
	});
}

void GaussianRenderer::Bin()
{
	const auto& visible = mProjected;
	// Bound both the binning and visibility caches. Large projected
	// footprints fall back to ordered streaming, with identical alpha math.
	constexpr size_t BIN_BYTES = 96 * 1024 * 1024;
	mVisibility.resize(mTiles * mTiles);
	uint64_t references = 0;
	for (const auto& p : visible)
		references += uint64_t((p.y1 - 1) / TILE + 1 - p.y0 / TILE) * ((p.x1 - 1) / TILE + 1 - p.x0 / TILE);
	if (references > BIN_BYTES / sizeof(uint32_t))
	{
		for (auto& tile : mVisibility) tile.scanAll = true;
	}
	else
	{
		// A tile inherits the global front-to-back ordering.
		for (size_t i = 0; i < visible.size(); ++i)
		{
			const auto& p = visible[i];
			for (int y = p.y0 / TILE; y <= (p.y1 - 1) / TILE; ++y)
				for (int x = p.x0 / TILE; x <= (p.x1 - 1) / TILE; ++x)
					mVisibility[y * mTiles + x].splats.push_back(uint32_t(i));
		}
	}

	PDEThreads::Run(mVisibility.size(), mWorkers, [&](size_t id) { CacheTile(id); });
}

void GaussianRenderer::CacheTile(size_t id)
{
	// Retain the depth-ordered bins. Erasing an opaque foreground splat
	// can expose hits that were absent from the early-terminated cache.
	constexpr size_t HIT_BYTES = 128 * 1024 * 1024;
	const size_t capacity = HIT_BYTES / (sizeof(Contribution) * mVisibility.size());
	auto& tile = mVisibility[id];
	tile.hits.clear();
	tile.cached = false;
	tile.cached = ForEachHit(id, [&](Contribution hit) {
		if (tile.hits.size() >= capacity) return false;
		tile.hits.push_back(hit);
		return true;
	});
	if (!tile.cached) std::vector<Contribution>().swap(tile.hits);
}

template <class Visit>
bool GaussianRenderer::ForEachHit(size_t id, Visit visit) const
{
	const auto& tile = mVisibility[id];
	if (tile.cached)
	{
		for (const auto& hit : tile.hits)
			if (!visit(hit)) return false;
		return true;
	}
	const int left = int(id % mTiles) * TILE, top = int(id / mTiles) * TILE;
	int remaining = std::min(TILE, mSize - left) * std::min(TILE, mSize - top);
	std::array<float, TILE * TILE> transmittance;
	transmittance.fill(1);
	const size_t count = tile.scanAll ? mProjected.size() : tile.splats.size();
	for (size_t i = 0; i < count && remaining; ++i)
	{
		const auto& p = mProjected[tile.scanAll ? i : tile.splats[i]];
		const bool mirror = p.id >= mScene.splats.size();
		const auto splat = mirror ? p.id - mScene.splats.size() : p.id;
		if (mErased[splat]) continue;
		if (p.x1 <= left || p.x0 >= left + TILE || p.y1 <= top || p.y0 >= top + TILE)
			continue;
		for (int y = std::max(top, p.y0); y < std::min(top + TILE, p.y1); ++y)
		{
			const double dy = y + 0.5 - p.y;
			for (int x = std::max(left, p.x0); x < std::min(left + TILE, p.x1); ++x)
			{
				const auto slot = uint16_t((y - top) * TILE + x - left);
				auto& t = transmittance[slot];
				if (t < 1e-4f) continue;
				const double dx = x + 0.5 - p.x;
				const double r2 = dx * (p.a * dx + 2 * p.b * dy) + p.c * dy * dy;
				if (r2 > p.cutoff) continue;
				const float alpha = std::min(0.99f, mScene.splats[splat].opacity * float(std::exp(-0.5 * r2)));
				if (!visit(Contribution{p.id, t * alpha * (mirror ? 0.55f : 1.0f), slot})) return false;
				t *= 1 - alpha;
				if (t < 1e-4f) --remaining;
			}
		}
	}
	return true;
}

Color GaussianRenderer::ProjectColor(size_t id, Color dc) const
{
	Color rgb = Color(0.5f) + Gaussian::C0 * dc;
	if (!mDirectional.empty()) rgb += mDirectional[id];
	if (!std::isfinite(glm::length(Vector3d(rgb))))
		throw std::invalid_argument("Non-finite splat color.");
	return glm::max(rgb, Color(0));
}

void GaussianRenderer::RenderTile(size_t tile, const std::vector<Color>& colors, std::vector<uint32_t>& pixels) const
{
	const int left = int(tile % mTiles) * TILE, top = int(tile / mTiles) * TILE;
	std::array<Color, TILE * TILE> sum;
	sum.fill(Color(0));
	ForEachHit(tile, [&](const Contribution& hit) {
		sum[hit.pixel] += hit.weight * colors[hit.id];
		return true;
	});
	for (int y = 0; y < TILE && y + top < mSize; ++y)
		for (int x = 0; x < TILE && x + left < mSize; ++x)
			pixels[(y + top) * mSize + x + left] = Pack(sum[y * TILE + x]);
}

std::vector<Color> GaussianRenderer::ProjectColors(const std::vector<Color>& dc) const
{
	if (dc.size() != mScene.splats.size() || mVisibility.empty())
		throw std::invalid_argument("Set the splat camera and supply all Gaussian colors.");
	std::vector<Color> colors(mLayers * dc.size());
	for (size_t k = 0; k < mLayers; ++k)
		for (size_t i = 0; i < dc.size(); ++i)
		{
			const auto id = k * dc.size() + i;
			colors[id] = ProjectColor(id, dc[i]);
		}
	return colors;
}

std::vector<uint32_t> GaussianRenderer::Render(const std::vector<Color>& dc) const
{
	const auto colors = ProjectColors(dc);
	std::vector<uint32_t> pixels(mSize * mSize, 0xff000000u);
	PDEThreads::Run(mVisibility.size(), mWorkers, [&](size_t tile) { RenderTile(tile, colors, pixels); });
	return pixels;
}

std::vector<uint32_t> GaussianRenderer::RenderOriginal() const
{
	std::vector<Color> dc;
	dc.reserve(mScene.splats.size());
	for (const auto& g : mScene.splats)
		dc.push_back(g.dc);
	return Render(dc);
}

void GaussianRenderer::PrepareEditing(const std::vector<Color>& dc, const std::vector<uint8_t>& erased)
{
	if (erased.size() != mScene.splats.size()) throw std::invalid_argument("Missing erase flags.");
	mEditColors = ProjectColors(dc);
	if (mErased != erased)
	{
		mErased = erased;
		PDEThreads::Run(mVisibility.size(), mWorkers, [&](size_t i) { CacheTile(i); });
	}
}

std::vector<GaussianRenderer::Pick> GaussianRenderer::VisibleSplats(bool through) const
{
	if (mVisibility.empty()) throw std::logic_error("Set the camera before picking.");
	if (through)
	{
		// Through-erase is an explicit selection of projected centers, at
		// every depth. It must never select a virtual mirror copy.
		std::vector<Pick> result;
		for (size_t i = 0; i < mScene.splats.size(); ++i)
		{
			Vector3d p, dx, dy;
			if (!mErased[i] && mCamera.Project(mScene.splats[i].center, p, dx, dy) &&
			    p.x >= 0 && p.y >= 0 && p.x < mSize && p.y < mSize)
				result.push_back({uint32_t(i), int(p.x), int(p.y)});
		}
		return result;
	}
	// Reuse T * alpha from the renderer. A center projected onto the back
	// of the model must not win a pick just because it is near the mouse.
	std::vector<float> best(mScene.splats.size(), 0);
	std::vector<Vector2i> pixel(best.size());
	for (size_t tile = 0; tile < mVisibility.size(); ++tile)
	{
		const int left = int(tile % mTiles) * TILE, top = int(tile / mTiles) * TILE;
		ForEachHit(tile, [&](const Contribution& hit) {
			// Pick only the direct view, never a virtual reflection.
			if (hit.id >= best.size() || hit.weight < 0.02f || hit.weight < best[hit.id]) return true;
			const Vector2i pos(left + hit.pixel % TILE, top + hit.pixel / TILE);
			if (hit.weight == best[hit.id])
			{
				// Alpha is capped at 0.99. On a flat maximum prefer the
				// nearest visible pixel to the projected Gaussian center.
				Vector3d center, dx, dy;
				if (!mCamera.Project(mScene.splats[hit.id].center, center, dx, dy)) return true;
				const auto distance2 = [&](Vector2i p) {
					const auto d = glm::dvec2(p) + 0.5 - glm::dvec2(center);
					return glm::dot(d, d);
				};
				if (distance2(pos) >= distance2(pixel[hit.id])) return true;
			}
			best[hit.id] = hit.weight;
			pixel[hit.id] = pos;
			return true;
		});
	}
	std::vector<Pick> result;
	for (size_t i = 0; i < best.size(); ++i)
		if (best[i] > 0 && mScene.splats[i].Active())
			result.push_back({uint32_t(i), pixel[i].x, pixel[i].y});
	return result;
}

void GaussianRenderer::Repaint(const std::vector<Color>& dc, const std::vector<uint8_t>& erased,
                               const std::vector<uint32_t>& changed, std::vector<uint32_t>& pixels)
{
	if (mEditColors.empty() || dc.size() != mScene.splats.size() || erased.size() != dc.size() ||
	    pixels.size() != size_t(mSize) * mSize)
		throw std::invalid_argument("Prepare editing for this camera before updating the image.");
	std::vector<bool> marked(mVisibility.size());
	std::vector<size_t> tiles;
	bool recache = false;
	for (const auto id : changed)
	{
		if (id >= dc.size()) throw std::out_of_range("Invalid edited splat.");
		recache |= mErased[id] != erased[id];
		mErased[id] = erased[id];
		for (size_t layer = 0; layer < mLayers; ++layer)
		{
			const auto slot = id + layer * dc.size();
			const auto& box = mTileBounds[slot];
			mEditColors[slot] = ProjectColor(slot, dc[id]);
			for (int y = box.y0; y <= box.y1; ++y)
				for (int x = box.x0; x <= box.x1; ++x)
				{
					const size_t tile = y * mTiles + x;
					if (marked[tile]) continue;
					marked[tile] = true;
					tiles.push_back(tile);
				}
		}
	}
	PDEThreads::Run(tiles.size(), mWorkers, [&](size_t i) {
		if (recache) CacheTile(tiles[i]);
		RenderTile(tiles[i], mEditColors, pixels);
	});
}

std::vector<float> GaussianRenderer::Coverage() const
{
	if (mVisibility.empty()) throw std::logic_error("Set the camera before measuring coverage.");
	std::vector<float> mask(size_t(mSize) * mSize, 0);
	PDEThreads::Run(mVisibility.size(), mWorkers, [&](size_t tile) {
		const int left = int(tile % mTiles) * TILE, top = int(tile / mTiles) * TILE;
		ForEachHit(tile, [&](const Contribution& hit) {
			mask[(top + hit.pixel / TILE) * mSize + left + hit.pixel % TILE] += hit.weight;
			return true;
		});
	});
	return mask;
}

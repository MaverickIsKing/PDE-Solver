#pragma once
#include "GaussianGraph.h"
#include "GaussianRenderer.h"
#include "display/Display.h"

// All views share the same projection, ordering and transmittance cache.
class GaussianImage
{
public:
	enum View { ESTIMATE = 1, REFERENCE, ABS_ERROR, ORIGINAL };
	GaussianImage(const GaussianScene& scene, const GaussianField& field, int size, unsigned workers);
	void SetCamera(const GaussianCamera& camera) { mRenderer.SetCamera(camera); }
	std::vector<uint32_t> Render(size_t frame, View view) const;
	void Save(const std::filesystem::path& prefix) const;
	Display::Source Preview(const std::string& title, const GaussianCamera& camera,
	                        const PDESolver::Options& options, unsigned workers);

private:
	std::vector<Color> Colors(size_t frame, View view) const;

	const GaussianScene& mScene;
	const GaussianField& mField;
	int mSize;
	GaussianRenderer mRenderer;
};

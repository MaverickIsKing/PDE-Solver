#pragma once
#include "GaussianCapture.h"
#include "GaussianDenoise.h"
#include "ImageScore.h"
#include "display/Display.h"

// Every row is a fixed camera. Columns share ellipses, visibility and the
// reference image. Only the per-splat color array changes between methods.
class ComparisonImage
{
public:
	ComparisonImage(const GaussianScene& scene, const GaussianDenoise::Result& colors,
	                const std::vector<GaussianCapture::View>& targets, bool photos, unsigned workers);
	void Print() const;
	void Save(const std::filesystem::path& prefix) const;
	Display::Source Preview(const PDESolver::Options& sampling, unsigned workers) const;

private:
	enum Column { ORIGINAL, WOP, TARGET, PCG };
	struct Row
	{
		std::string id;
		std::array<std::vector<uint32_t>, 4> pixels;
		std::array<ImageScore, 4> scores;
	};
	const GaussianScene& mScene;
	const GaussianDenoise::Result& mColors;
	bool mPhotos;
	double mRenderSeconds = 0;
	std::vector<Row> mViews;
	Row mTotal;
};

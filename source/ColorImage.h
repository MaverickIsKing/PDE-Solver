#pragma once
#include "GaussianDenoise.h"
#include "GaussianRenderer.h"
#include "display/Display.h"

// Compare images after compositing. The clean target is available only in
// the deliberate corruption experiment and never enters the PDE solve.
class ColorImage
{
public:
	struct Score
	{
		size_t pixels = 0;
		double inputSquared = 0, restoredSquared = 0;
		void Add(const Score& other);
		std::string PSNR() const;
		double RMSE() const;
	};

	ColorImage(const GaussianScene& scene, const GaussianDenoise::Result& colors,
	           bool synthetic, int size, unsigned workers);
	void SetCamera(const GaussianCamera& camera);
	const Score& GetScore() const { return mScore; }
	void Save(const std::filesystem::path& prefix) const;
	Display::Source Preview(const GaussianCamera& camera, const PDESolver::Options& sampling, unsigned workers);

private:
	const GaussianScene& mScene;
	const GaussianDenoise::Result& mColors;
	bool mSynthetic;
	int mSize;
	GaussianRenderer mRenderer;
	Score mScore;
	std::vector<uint32_t> mInput, mRestored, mClean, mError;
};

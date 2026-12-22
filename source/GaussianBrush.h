#pragma once
#include "GaussianSharing.h"
#include "GaussianRenderer.h"
#include <deque>
#include <unordered_map>

class GaussianBrush
{
public:
	GaussianBrush(const GaussianScene& scene, const std::vector<double>& confidence, unsigned workers);
	void SetCamera(const GaussianCamera& camera, bool mirror = false);
	bool Paint(const BrushStroke& stroke, const GaussianRGB::Options& sampling);
	bool Undo();
	GaussianSharing::Usage Inspect() const;
	const std::vector<Color>& Colors() const { return mColors; }
	const std::vector<uint32_t>& Original() const { return mOriginal; }
	const std::vector<uint32_t>& Edited() const { return mEdited; }
	bool Changed() const { return mChanged != 0 || mRemoved != 0; }
	size_t Removed() const { return mRemoved; }
	size_t ProjectedCount() const { return mRenderer.ProjectedCount(); }
	unsigned Workers() const { return mWorkers; }
	double LastMilliseconds() const { return mMilliseconds; }
	const GaussianRGB::Result& LastSolve() const { return mResult; }
	const GaussianGraph& Graph() const { return mGraph; }
	const std::vector<Vector3d>& Delta() const { return mDelta; }
	const std::vector<uint32_t>& Rows() const { return mRows; }
	const std::vector<GaussianRenderer::Pick>& Picks() const { return mPicks; }

private:
	struct Change
	{
		bool erase;
		std::unordered_map<uint32_t, Color> before;
	};
	static constexpr int BIN = 16, COUNT = BrushStroke::SIDE / BIN;
	const GaussianScene& mScene;
	unsigned mWorkers;
	GaussianGraph mGraph;
	GaussianRGB mSolver;
	GaussianRenderer mRenderer;
	std::vector<uint32_t> mRows, mOriginal, mEdited;
	std::vector<GaussianRenderer::Pick> mPicks;
	std::vector<std::vector<uint32_t>> mBins;
	std::vector<Color> mColors;
	std::vector<Vector3d> mDelta;
	GaussianRGB::Result mResult;
	GaussianRGB::Options mSampling;
	std::deque<Change> mHistory;
	size_t mChanged = 0, mRemoved = 0;
	double mMilliseconds = 0;
	bool mNewStroke = true, mPicksDirty = false, mThrough = false;

	void UpdatePicks(bool through);
	void ClearSelection();
	void SetColor(uint32_t id, Color dc);
	void Select(const BrushStroke& stroke);
};

#pragma once
#include "BrushStroke.h"
#include "GaussianGraph.h"
#include "GaussianRenderer.h"
#include "display/Display.h"
#include <deque>
#include <unordered_map>

// The guide graph is fixed for an editing session. Each mouse movement
// changes the forcing term and requests a small set of output colors.
class GaussianBrush
{
public:
	static constexpr double STRENGTH = 0.35;
	GaussianBrush(const GaussianScene& scene, const std::vector<double>& confidence, unsigned workers);
	void SetCamera(const GaussianCamera& camera);
	bool Paint(const BrushStroke& stroke, const PDESolver::Options& sampling);
	bool Undo();
	Display::Source Preview(const GaussianCamera& camera, const PDESolver::Options& sampling);
	const std::vector<Color>& Colors() const { return mColors; }
	const std::vector<uint32_t>& Original() const { return mOriginal; }
	const std::vector<uint32_t>& Edited() const { return mEdited; }
	bool Changed() const { return mChanged != 0; }
	double LastMilliseconds() const { return mMilliseconds; }

	// The optional benchmark reads the exact right-hand side and requested
	// indices of a real dab without running a reference solve in the editor.
	const GaussianGraph& Graph() const { return mGraph; }
	const GaussianGraph::RGB& Delta() const { return mDelta; }
	const std::vector<uint32_t>& Rows() const { return mRows; }

private:
	using Change = std::unordered_map<uint32_t, Color>;
	static constexpr int BIN = 16, COUNT = BrushStroke::SIDE / BIN;
	const GaussianScene& mScene;
	unsigned mWorkers;
	GaussianGraph mGraph;
	GaussianRenderer mRenderer;
	std::vector<uint32_t> mRowForSplat, mRows, mOriginal, mEdited;
	std::vector<std::vector<GaussianRenderer::Pick>> mBins;
	std::vector<Color> mColors;
	GaussianGraph::RGB mDelta;
	std::deque<Change> mHistory;
	size_t mChanged = 0;
	double mMilliseconds = 0;
	bool mNewStroke = true;

	void ClearSelection();
	void SetColor(uint32_t id, Color dc);
	void Select(const BrushStroke& stroke);
};

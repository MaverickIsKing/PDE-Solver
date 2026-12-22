#pragma once
#include "Canvas.h"
#include "BrushStroke.h"
#include "OrbitCamera.h"
#include "ColorMap.h"
#include <array>
#include <functional>
#include <optional>

// The preview owns playback and interaction. A source borrows completed
// solver results and provides one square image per requested field.
class Display
{
public:
	enum View { COMPARE, FIRST, SECOND, THIRD, FOURTH };
	enum class Action
	{
		Idle, Compare, First, Second, Third, Fourth, Restart, Previous, Play, Next, Seek,
		Orbit, Left, Right, Up, Down, Closer, Further, CycleUp, Reset, Close, Paint, Undo
	};
	using Camera = OrbitCamera;
	struct Frame
	{
		double time, rmse;
	};
	struct Source
	{
		std::string title, method, scoreLabel = "PSNR";
		std::array<std::string, 4> names{"Estimate", "Exact solution", "Absolute error", ""};
		std::array<std::optional<ColorMap>, 4> maps{};
		std::vector<Frame> frames;
		// Calibrated views use the frame controls, starting paused.
		std::vector<std::string> cameras;
		int side = 0, walks = 0;
		unsigned workers = 1;
		uint64_t seed = 1;
		size_t samples = 0, probes = 0;
		std::function<std::vector<uint32_t>(size_t, View)> render;
		Camera camera;
		std::function<void(Camera)> setCamera;
		// RGB restoration measures error after projection, so the score
		// must follow the viewpoint. Scalar errors stay in solver space.
		std::function<std::string(size_t)> score;
		std::function<std::string(size_t, View)> caption;
		// Painting reuses the same camera, canvas and MiniFB event loop.
		std::function<bool(const BrushStroke&)> paint;
		std::function<bool()> undo;
	};

	explicit Display(Source source);
	int Width() const { return WIDTH; }
	int Height() const { return (mSource.paint ? EDIT_TOP + BrushStroke::SIDE + 18 : FOOT + (Animated() ? TRANSPORT : 0)) + STATUS; }
	bool Animated() const { return mSource.frames.size() > 1; }
	bool Playing() const { return mPlaying; }
	bool Closed() const { return mClosed; }
	View CurrentView() const { return mView; }
	size_t Index() const { return mIndex; }
	const Camera& GetCamera() const { return mCamera; }
	std::string Title() const;
	void Execute(Action action);
	void Pointer(int x, int y, bool down, double scroll);
	void Advance(double seconds);
	const std::vector<uint32_t>& Draw();

private:
	static constexpr int WIDTH = 1152, HEADER = 58, FIELD = 384, FOOT = HEADER + FIELD + 88;
	static constexpr int EDIT_TOP = HEADER + 42, HALF = WIDTH / 2, MARGIN = (HALF - BrushStroke::SIDE) / 2;
	static constexpr int PALETTE_X = 344, SWATCH = 46;
	static constexpr int TRANSPORT = 60, STATUS = 42;
	static constexpr int TRACK_LEFT = 286, TRACK_RIGHT = WIDTH - 214;
	Source mSource;
	Camera mCamera;
	Canvas mCanvas;
	std::array<std::vector<uint32_t>, 4> mImages;
	size_t mIndex = 0;
	View mView = COMPARE;
	Action mHover = Action::Idle, mDrag = Action::Idle;
	int mX = 0, mY = 0;
	int mColor = 0, mRadius = 16;
	double mElapsed = 0;
	bool mPressed = false, mPlaying = false, mClosed = false, mDirty = true, mCameraDirty = false;

	Action Hit(int x, int y) const;
	void SetFrame(size_t index);
	void SetCamera(Camera camera);
	void Seek(int x);
	void DrawEditor();
	void DrawHeader();
	void DrawPanel(int x, int width, View view);
	void DrawPlayback();
	void DrawStatus();
};

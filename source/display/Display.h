#pragma once
#include "Canvas.h"
#include "GaussianBrush.h"

// The editor keeps one view shared by both images. The window adapter
// supplies coordinates in this canvas regardless of native window size.
class Display
{
public:
	enum class Action
	{
		Idle, First, Second, Third, Fourth, Erase, Undo, Orbit, Paint,
		Left, Right, Up, Down, Closer, Further, CycleUp, Reset, Mirror, Inspect, Close
	};
	Display(GaussianBrush& brush, OrbitCamera camera, GaussianRGB::Options sampling, bool mirror = false);
	int Width() const { return WIDTH; }
	int Height() const { return HEIGHT; }
	bool Closed() const { return mClosed; }
	const OrbitCamera& GetCamera() const { return mCamera; }
	void Execute(Action action);
	void Pointer(int x, int y, bool down, double scroll, bool shift = false);
	const std::vector<uint32_t>& Draw();

private:
	static constexpr int WIDTH = 1152, HEIGHT = 672, HEADER = 58, STATUS = 42, TOP = HEADER + 42;
	static constexpr int HALF = WIDTH / 2, MARGIN = (HALF - BrushStroke::SIDE) / 2;
	static constexpr int PALETTE = 246, SWATCH = 42, ERASE = 492, UNDO = WIDTH - MARGIN - 92;
	GaussianBrush& mBrush;
	OrbitCamera mStart, mCamera;
	GaussianRGB::Options mSampling;
	Canvas mCanvas{WIDTH, HEIGHT};
	Action mHover = Action::Idle, mDrag = Action::Idle;
	std::string mInspection;
	int mX = 0, mY = 0, mColor = 0, mRadius = 16;
	bool mMirror, mErase = false, mThrough = false, mPressed = false, mClosed = false, mDirty = true;

	Action Hit(int x, int y) const;
	void SetCamera(OrbitCamera camera);
};

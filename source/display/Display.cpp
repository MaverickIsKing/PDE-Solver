#include "Display.h"
#include <iomanip>
#include <sstream>

Display::Display(GaussianBrush& brush, OrbitCamera camera, GaussianRGB::Options sampling, bool mirror)
    : mBrush(brush), mStart(camera), mCamera(camera), mSampling(sampling), mMirror(mirror)
{
	SetCamera(mCamera);
}

void Display::SetCamera(OrbitCamera camera)
{
	camera.pitch = std::clamp(camera.pitch, mMirror ? 3.0 : -89.0, 89.0);
	camera.yaw = std::remainder(camera.yaw, 360.0);
	camera.zoom = std::clamp(camera.zoom, 0.1, 3.0);
	mInspection.clear();
	mCamera = camera;
	mBrush.SetCamera(mCamera, mMirror);
	mDirty = true;
}

void Display::Execute(Action action)
{
	if (mClosed || action == Action::Idle) return;
	mDrag = Action::Idle;
	mDirty = true;
	if (action == Action::Inspect)
	{
		if (!mInspection.empty()) { mInspection.clear(); return; }
		if (mErase || !mBrush.LastSolve().paths) { mInspection = "Paint a visible surface first"; return; }
		try
		{
			const auto usage = mBrush.Inspect();
			std::ostringstream out;
			out << std::fixed << std::setprecision(2) << double(usage.links) / usage.paths
			    << " estimates/path    " << std::setprecision(1) << 100.0 * usage.multiple / usage.paths
			    << "% shared    " << mBrush.LastSolve().bytes / 1024.0 << " KiB";
			mInspection = out.str();
		}
		catch (const std::bad_alloc&) { mInspection = "Insufficient memory to record paths"; }
		return;
	}
	mInspection.clear();
	if (action >= Action::First && action <= Action::Fourth)
	{
		mColor = int(action) - int(Action::First);
		mErase = false;
		return;
	}
	auto camera = mCamera;
	switch (action)
	{
	case Action::Erase: mErase = !mErase; return;
	case Action::Undo: mBrush.Undo(); return;
	case Action::Left: camera.yaw -= 10; break;
	case Action::Right: camera.yaw += 10; break;
	case Action::Up: camera.pitch += 5; break;
	case Action::Down: camera.pitch -= 5; break;
	case Action::Closer: camera.zoom *= 1.1; break;
	case Action::Further: camera.zoom /= 1.1; break;
	case Action::CycleUp: camera.CycleUp(); break;
	case Action::Reset: camera = mStart; break;
	case Action::Mirror: mMirror = !mMirror; break;
	case Action::Close: mClosed = true; return;
	default: return;
	}
	SetCamera(camera);
}

Display::Action Display::Hit(int x, int y) const
{
	if (x < 0 || x >= WIDTH || y < 0 || y >= HEIGHT) return Action::Idle;
	if (y >= 12 && y < HEADER - 12)
	{
		if (x >= PALETTE && x < PALETTE + 4 * SWATCH)
			return Action(int(Action::First) + (x - PALETTE) / SWATCH);
		if (x >= ERASE && x < ERASE + 92) return Action::Erase;
		if (x >= UNDO && x < UNDO + 92) return Action::Undo;
	}
	if (y >= TOP && y < TOP + BrushStroke::SIDE && x % HALF >= MARGIN && x % HALF < HALF - MARGIN)
		return x < HALF ? Action::Orbit : Action::Paint;
	if (y >= HEIGHT - STATUS)
	{
		if (x >= 320 && x < 510) return Action::Inspect;
		if (x >= 555 && x < 705) return Action::Mirror;
		if (x >= 727 && x < 830) return Action::CycleUp;
		if (x >= 845 && x < 954) return Action::Reset;
		if (x >= 997 && x < WIDTH - 16) return Action::Close;
	}
	return Action::Idle;
}

void Display::Pointer(int x, int y, bool down, double scroll, bool shift)
{
	if (mClosed) return;
	const auto hit = Hit(x, y);
	const bool begin = down && !mPressed, moved = x != mX || y != mY;
	if (hit != mHover || (moved && hit == Action::Paint)) mDirty = true;
	mHover = hit;
	if (begin)
	{
		if (hit == Action::Paint || hit == Action::Orbit)
		{
			mDrag = hit;
			// Decide whether to drill through on press, never halfway through a drag.
			mThrough = mErase && shift;
		}
		else Execute(hit);
	}
	// Re-entering the image with the button held cannot draw a long chord.
	if (!down || hit != mDrag) mDrag = Action::Idle;
	if (scroll && std::isfinite(scroll))
	{
		if (hit == Action::Paint)
		{
			mRadius = std::clamp(mRadius + (scroll > 0 ? 2 : -2), 1, BrushStroke::MAX_RADIUS);
			mDirty = true;
		}
		else if (hit == Action::Orbit) Execute(scroll > 0 ? Action::Closer : Action::Further);
	}
	if (mDrag == Action::Paint && (begin || moved))
	{
		mInspection.clear();
		const int left = HALF + MARGIN;
		mBrush.Paint({(begin ? x : mX) - left, (begin ? y : mY) - TOP, x - left, y - TOP,
		              mRadius, BrushStroke::PALETTE[mColor], begin, mErase, mThrough}, mSampling);
		mDirty = true;
	}
	else if (mDrag == Action::Orbit && moved && !begin)
	{
		auto camera = mCamera;
		camera.yaw -= 0.45 * (x - mX);
		camera.pitch += 0.35 * (y - mY);
		SetCamera(camera);
	}
	mX = x;
	mY = y;
	mPressed = down;
}

#include "Display.h"
#include <cmath>
#include <sstream>
#include <stdexcept>
#include <utility>

Display::Display(Source source)
    : mSource(std::move(source)), mCamera(mSource.camera), mCanvas(WIDTH, Height())
{
	if (mSource.frames.empty() || mSource.side < 1 || mSource.side > 2048 || !mSource.render)
		throw std::invalid_argument("A preview needs a renderer and complete frames.");
	if (mSource.paint && (mSource.side != BrushStroke::SIDE || Animated() || !mSource.undo ||
	                      !mSource.setCamera || !mSource.score))
		throw std::invalid_argument("Editing needs a fixed canvas, undo, camera and a solve readout.");
	double previous = -1;
	for (const auto& frame : mSource.frames)
	{
		if (!std::isfinite(frame.rmse) || frame.rmse < 0 || !std::isfinite(frame.time) ||
		    (Animated() && (frame.time < 0 || frame.time <= previous)))
			throw std::invalid_argument("Invalid preview time or error.");
		previous = frame.time;
	}
	for (const auto& map : mSource.maps)
		if (map && !(std::isfinite(map->low) && std::isfinite(map->high) && map->high >= map->low))
			throw std::invalid_argument("Invalid preview color scale.");
	if (!mSource.cameras.empty() && mSource.cameras.size() != mSource.frames.size())
		throw std::invalid_argument("Expected one camera label per frame.");
	mPlaying = Animated() && mSource.cameras.empty();
}

std::string Display::Title() const
{
	std::ostringstream out;
	out << "PDE Solver  /  " << mSource.title << "  /  " << mSource.method;
	if (!mSource.score)
		out << "    RMSE " << mSource.frames[mIndex].rmse;
	if (!mSource.cameras.empty())
		out << "    View " << mSource.cameras[mIndex];
	else if (Animated())
		out << "    t " << mSource.frames[mIndex].time << "/" << mSource.frames.back().time;
	return out.str();
}

void Display::SetFrame(size_t index)
{
	mElapsed = 0;
	if (mIndex == index) return;
	mIndex = index;
	for (auto& image : mImages) image.clear();
	mDirty = true;
}

void Display::SetCamera(Camera camera)
{
	if (!mSource.setCamera) return;
	camera.pitch = std::clamp(camera.pitch, -89.0, 89.0);
	camera.yaw = std::remainder(camera.yaw, 360.0);
	camera.zoom = std::clamp(camera.zoom, 0.1, 3.0);
	if (camera.yaw == mCamera.yaw && camera.pitch == mCamera.pitch && camera.zoom == mCamera.zoom && camera.up == mCamera.up)
		return;
	mCamera = camera;
	mCameraDirty = mDirty = true;
}

void Display::Execute(Action action)
{
	if (mSource.paint)
	{
		if (action >= Action::First && action <= Action::Fourth)
		{
			mColor = int(action) - int(Action::First);
			mDirty = true;
			return;
		}
		if (action == Action::Undo)
		{
			if (mSource.undo()) mImages[1].clear();
			mDrag = Action::Idle;
			mDirty = true;
			return;
		}
	}
	const size_t last = mSource.frames.size() - 1;
	Camera camera = mCamera;
	switch (action)
	{
	case Action::Compare: mView = COMPARE; break;
	case Action::First: mView = FIRST; break;
	case Action::Second: mView = SECOND; break;
	case Action::Third: mView = THIRD; break;
	case Action::Fourth:
		if (!mSource.names[3].empty()) mView = FOURTH;
		break;
	case Action::Restart:
	case Action::Play:
		if (!Animated()) return;
		if (action == Action::Restart || mIndex == last)
		{
			SetFrame(0);
			mPlaying = true;
		}
		else mPlaying = !mPlaying;
		mElapsed = 0;
		break;
	case Action::Previous:
	case Action::Next:
		mPlaying = false;
		SetFrame(action == Action::Previous ? (mIndex ? mIndex - 1 : 0) : std::min(mIndex + 1, last));
		break;
	case Action::Left: camera.yaw -= 10; break;
	case Action::Right: camera.yaw += 10; break;
	case Action::Up: camera.pitch += 5; break;
	case Action::Down: camera.pitch -= 5; break;
	case Action::Closer: camera.zoom *= 1.1; break;
	case Action::Further: camera.zoom /= 1.1; break;
	case Action::CycleUp: camera.CycleUp(); break;
	case Action::Reset: camera = mSource.camera; break;
	case Action::Close: mClosed = true; break;
	default: return;
	}
	SetCamera(camera);
	mDirty = true;
}

void Display::Advance(double seconds)
{
	if (!mPlaying || !std::isfinite(seconds) || seconds <= 0 || mClosed)
		return;
	mElapsed += seconds;
	const size_t last = mSource.frames.size() - 1;
	// Show every completed frame, even on a slow display.
	if (mElapsed >= std::max(1.0 / 30, 6.0 / last))
	{
		SetFrame(mIndex + 1);
		mPlaying = mIndex < last;
	}
}

Display::Action Display::Hit(int x, int y) const
{
	if (x < 0 || x >= WIDTH || y < 0 || y >= Height()) return Action::Idle;
	if (mSource.paint && y < Height() - STATUS)
	{
		if (y >= 10 && y < HEADER - 10)
		{
			if (x >= PALETTE_X && x < PALETTE_X + 4 * SWATCH)
				return Action(int(Action::First) + (x - PALETTE_X) / SWATCH);
			if (x >= WIDTH - 110 && x < WIDTH - 18) return Action::Undo;
		}
		if (y >= EDIT_TOP && y < EDIT_TOP + BrushStroke::SIDE &&
		    x % HALF >= MARGIN && x % HALF < HALF - MARGIN)
			return x < HALF ? Action::Orbit : Action::Paint;
		return Action::Idle;
	}
	if (y < HEADER)
	{
		if (y < 12 || y >= HEADER - 12) return Action::Idle;
		const int start = WIDTH - 18 - (mSource.names[3].empty() ? 108 : 216);
		if (x >= start && x < start + 108) return Action::Compare;
		if (x >= start + 108 && x < WIDTH - 18) return Action::Fourth;
	}
	else if (y < FOOT)
	{
		if (y >= HEADER + 42 && y < HEADER + 42 + FIELD && mSource.setCamera)
			return Action::Orbit;
		if (mView != COMPARE) return Action::Compare;
		const Action views[] = {Action::First, Action::Second, Action::Third};
		return views[x / FIELD];
	}
	else if (y >= Height() - STATUS)
	{
		if (x >= WIDTH - 106) return Action::Close;
		if (mSource.setCamera && x >= WIDTH - 304 && x < WIDTH - 220) return Action::CycleUp;
		if (mSource.setCamera && x >= WIDTH - 210 && x < WIDTH - 124) return Action::Reset;
	}
	else if (Animated() && y >= FOOT + 10 && y < FOOT + 50)
	{
		if (x >= TRACK_LEFT - 8 && x <= TRACK_RIGHT + 8) return Action::Seek;
		if (x >= 18 && x < 54) return Action::Restart;
		if (x >= 56 && x < 92) return Action::Previous;
		if (x >= 94 && x < 138) return Action::Play;
		if (x >= 140 && x < 176) return Action::Next;
	}
	return Action::Idle;
}

void Display::Seek(int x)
{
	const double t = std::clamp(double(x - TRACK_LEFT) / (TRACK_RIGHT - TRACK_LEFT), 0.0, 1.0);
	mPlaying = false;
	SetFrame(size_t(std::lround(t * (mSource.frames.size() - 1))));
	mDirty = true;
}

void Display::Pointer(int x, int y, bool down, double scroll)
{
	const Action hit = Hit(x, y);
	const bool moved = x != mX || y != mY;
	if (hit == Action::Paint && moved) mDirty = true;
	if (hit == Action::Paint && std::isfinite(scroll) && scroll != 0)
	{
		mRadius = std::clamp(mRadius + (scroll > 0 ? 2 : -2), 2, BrushStroke::MAX_RADIUS);
		mDirty = true;
	}
	if (hit != mHover)
	{
		mHover = hit;
		mDirty = true;
	}
	if (down && !mPressed)
	{
		mDrag = hit;
		Execute(hit);
	}
	if (down && mDrag == Action::Paint)
	{
		// Never draw a connecting line across the toolbar or the other view.
		if (hit != Action::Paint) mDrag = Action::Idle;
		else if ((!mPressed || moved) && !mCameraDirty)
		{
			const int left = HALF + MARGIN;
			const BrushStroke stroke{(mPressed ? mX : x) - left, (mPressed ? mY : y) - EDIT_TOP,
			                         x - left, y - EDIT_TOP, mRadius, BrushStroke::PALETTE[mColor], !mPressed};
			if (mSource.paint(stroke)) mImages[1].clear();
			mDirty = true;
		}
	}
	if (down && mDrag == Action::Seek) Seek(x);
	if (down && mPressed && mDrag == Action::Orbit && x >= 0 && y >= 0 && mX >= 0 && mY >= 0)
	{
		Camera camera = mCamera;
		camera.yaw += (x - mX) * 0.45;
		camera.pitch += (y - mY) * 0.35;
		SetCamera(camera);
	}
	if (hit == Action::Orbit && std::isfinite(scroll) && scroll != 0)
	{
		Camera camera = mCamera;
		camera.zoom *= std::pow(1.1, std::clamp(scroll, -5.0, 5.0));
		SetCamera(camera);
	}
	if (!down) mDrag = Action::Idle;
	mPressed = down;
	mX = x;
	mY = y;
}

const std::vector<uint32_t>& Display::Draw()
{
	if (!mDirty) return mCanvas.Pixels();
	// Coalesce mouse and keyboard movements into a single camera update.
	if (mCameraDirty)
	{
		mSource.setCamera(mCamera);
		for (auto& image : mImages) image.clear();
		mCameraDirty = false;
	}
	if (mSource.paint)
	{
		DrawEditor();
		DrawStatus();
		mDirty = false;
		return mCanvas.Pixels();
	}
	if (mView == COMPARE)
	{
		DrawPanel(0, FIELD, FIRST);
		DrawPanel(FIELD, FIELD, SECOND);
		DrawPanel(2 * FIELD, FIELD, THIRD);
	}
	else DrawPanel(0, WIDTH, mView);
	DrawHeader();
	if (Animated()) DrawPlayback();
	DrawStatus();
	mDirty = false;
	return mCanvas.Pixels();
}

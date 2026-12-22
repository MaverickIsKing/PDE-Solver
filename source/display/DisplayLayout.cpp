#include "Display.h"
#include <iomanip>
#include <sstream>

namespace
{
constexpr uint32_t PANEL = 0xff0d1013, BAR = 0xff1b2025, LINE = 0xff353d44, BUTTON = 0xff2b3238;
constexpr uint32_t WHITE = 0xffedf0f2, MUTED = 0xffa6b0b9, HOVER = 0xff414a51;
constexpr auto SMALL = Canvas::SMALL, LABEL = Canvas::LABEL, VALUE = Canvas::VALUE;

void Outline(Canvas& canvas, int x, int y, int w, int h, uint32_t color)
{
	canvas.Fill(x, y, w, 1, color);
	canvas.Fill(x, y + h - 1, w, 1, color);
	canvas.Fill(x, y, 1, h, color);
	canvas.Fill(x + w - 1, y, 1, h, color);
}
} // namespace

const std::vector<uint32_t>& Display::Draw()
{
	if (!mDirty) return mCanvas.Pixels();
	auto& c = mCanvas;
	const int y = HEADER / 2;
	c.Fill(0, 0, WIDTH, HEADER, BAR);
	c.Fill(0, HEADER - 1, WIDTH, 1, LINE);
	c.Text(MARGIN, y, "WoP Brush", Canvas::TITLE, WHITE);
	c.Fill(PALETTE - 20, y - 10, 1, 20, LINE);
	for (int i = 0; i < 4; ++i)
	{
		const int x = PALETTE + i * SWATCH;
		const bool selected = !mErase && i == mColor;
		c.Fill(x + 7, y - 11, 28, 22, BrushStroke::PALETTE[i]);
		if (selected || int(mHover) == int(Action::First) + i)
			Outline(c, x + 3, y - 15, 36, 30, selected ? WHITE : MUTED);
	}
	c.Text(PALETTE + 4 * SWATCH + 8, y, std::to_string(mRadius) + " px", VALUE, WHITE);
	const auto button = [&](int x, Action action, const std::string& text) {
		c.Fill(x, y - 17, 92, 34, mHover == action ? HOVER : BUTTON);
		c.Text(x + (92 - Canvas::Width(text, LABEL)) / 2, y, text, LABEL, WHITE);
	};
	button(ERASE, Action::Erase, "E  Erase");
	if (mErase) Outline(c, ERASE, y - 17, 92, 34, WHITE);
	button(UNDO, Action::Undo, "Z  Undo");

	const auto& result = mBrush.LastSolve();
	std::ostringstream status;
	if (!mInspection.empty()) status << mInspection;
	else if (mErase)
		status << mBrush.Removed() << " removed    " << mBrush.Graph().Size() - mBrush.Removed() << " remaining";
	else if (result.paths)
		status << mBrush.Rows().size() << " splats    " << result.paths << " paths    "
		       << std::fixed << std::setprecision(2) << mBrush.LastMilliseconds() << " ms";
	else
		status << mBrush.Workers() << " threads    " << mSampling.walks << " walks per splat";
	c.Text(HALF + MARGIN, y, status.str(), SMALL, WHITE);

	c.Fill(0, HEADER, WIDTH, HEIGHT - HEADER - STATUS, PANEL);
	c.Fill(HALF, HEADER, 1, HEIGHT - HEADER - STATUS, LINE);
	for (int i = 0; i < 2; ++i)
	{
		const int left = i * HALF + MARGIN;
		c.Text(left, HEADER + 21, i ? "Edited" : "Original", LABEL, WHITE);
		const std::string hint = !i ? "Drag to orbit    Scroll to zoom" :
		                         mErase ? "Drag to erase    Shift + drag through" : "Drag to paint    Scroll for size";
		c.Text(left + BrushStroke::SIDE - Canvas::Width(hint, SMALL), HEADER + 21, hint, SMALL, MUTED);
		c.Image(left, TOP, BrushStroke::SIDE, i ? mBrush.Edited() : mBrush.Original());
	}
	// This outline belongs to the canvas and is never in an exported BMP.
	if (mHover == Action::Paint)
		for (int i = 0; i <= mRadius; ++i)
		{
			const int j = int(std::lround(std::sqrt(double(mRadius * mRadius - i * i))));
			for (int dx : {i, -i})
				for (int dy : {j, -j})
				{
					const auto dot = [&](int a, int b) {
						if (a >= HALF + MARGIN && a < WIDTH - MARGIN && b >= TOP && b < TOP + BrushStroke::SIDE)
							c.Fill(a, b, 1, 1, WHITE);
					};
					dot(mX + dx, mY + dy);
					dot(mX + dy, mY + dx);
				}
		}

	const int foot = HEIGHT - STATUS / 2;
	c.Fill(0, HEIGHT - STATUS, WIDTH, STATUS, BAR);
	c.Fill(0, HEIGHT - STATUS, WIDTH, 1, LINE);
	c.Text(MARGIN, foot, mErase ? "E  Return to paint     Scroll for size" : "1-4  Choose color     E  Erase", SMALL, MUTED);
	const auto link = [&](int x, Action action, const std::string& text) {
		c.Text(x, foot, text, SMALL, mHover == action || (mMirror && action == Action::Mirror) ? WHITE : MUTED);
	};
	link(342, Action::Inspect, mInspection.empty() ? "I  Inspect paths" : "I  Back to brush");
	link(566, Action::Mirror, mMirror ? "M  Mirror on" : "M  Mirror off");
	link(739, Action::CycleUp, std::string("U  Up ") + mCamera.UpName());
	link(857, Action::Reset, "C  Reset view");
	link(1012, Action::Close, "Esc  Finish");
	mDirty = false;
	return c.Pixels();
}

#include "Display.h"
#include <iomanip>
#include <sstream>

namespace
{
constexpr uint32_t PANEL = 0xff0d1013, BAR = 0xff1b2025, LINE = 0xff353d44, BUTTON = 0xff2b3238;
constexpr uint32_t WHITE = 0xffedf0f2, MUTED = 0xff9faab3, ACCENT = 0xffffa04b;
constexpr uint32_t HOVER = 0xff414a51;
constexpr auto SMALL = Canvas::SMALL, LABEL = Canvas::LABEL, VALUE = Canvas::VALUE;

std::string Number(double n, int digits = 3)
{
	std::ostringstream out;
	if (std::abs(n) >= 1e4 || (n != 0 && std::abs(n) < std::pow(10.0, -digits)))
		out << std::scientific << std::setprecision(2) << n;
	else
		out << std::fixed << std::setprecision(digits) << n;
	return out.str();
}

std::string Count(size_t n)
{
	std::string text = std::to_string(n);
	for (int i = int(text.size()) - 3; i > 0; i -= 3)
		text.insert(i, ",");
	return text;
}

void Outline(Canvas& canvas, int x, int y, int w, int h, uint32_t color)
{
	canvas.Fill(x, y, w, 1, color);
	canvas.Fill(x, y + h - 1, w, 1, color);
	canvas.Fill(x, y, 1, h, color);
	canvas.Fill(x + w - 1, y, 1, h, color);
}

void Triangle(Canvas& canvas, int x, int y, int direction, uint32_t color)
{
	for (int j = -6; j <= 6; ++j)
	{
		const int w = 11 - 3 * std::abs(j) / 2;
		canvas.Fill(direction > 0 ? x - 5 : x + 5 - w, y + j, w, 1, color);
	}
}
} // namespace

void Display::DrawEditor()
{
	auto& c = mCanvas;
	const int y = HEADER / 2;
	c.Fill(0, 0, WIDTH, HEADER, BAR);
	c.Fill(0, HEADER - 1, WIDTH, 1, LINE);
	c.Text(MARGIN, y, mSource.title, Canvas::TITLE, WHITE);
	c.Text(219, y, "WoP", VALUE, MUTED);
	c.Fill(PALETTE_X - 24, y - 10, 1, 20, LINE);
	for (int i = 0; i < 4; ++i)
	{
		const int x = PALETTE_X + i * SWATCH;
		const bool hover = int(mHover) == int(Action::First) + i;
		c.Fill(x + 6, y - 11, 28, 22, BrushStroke::PALETTE[i]);
		if (i == mColor || hover) Outline(c, x + 2, y - 15, 36, 30, i == mColor ? WHITE : MUTED);
	}
	c.Text(PALETTE_X + 4 * SWATCH + 12, y, std::to_string(mRadius) + " px", VALUE, WHITE);
	c.Text(657, y, mSource.score(0), VALUE, WHITE);
	c.Fill(WIDTH - 110, y - 17, 92, 34, mHover == Action::Undo ? HOVER : BUTTON);
	c.Text(WIDTH - 96, y, "Z   Undo", LABEL, WHITE);

	c.Fill(0, HEADER, WIDTH, Height() - HEADER - STATUS, PANEL);
	c.Fill(HALF, HEADER, 1, Height() - HEADER - STATUS, LINE);
	for (int i = 0; i < 2; ++i)
	{
		const int left = i * HALF + MARGIN;
		auto& image = mImages[i];
		if (image.empty()) image = mSource.render(0, i ? SECOND : FIRST);
		c.Text(left, HEADER + 21, mSource.names[i], LABEL, WHITE);
		const std::string hint = i ? "Drag to paint    Scroll for size" : "Drag to orbit    Scroll to zoom";
		c.Text(left + BrushStroke::SIDE - Canvas::Width(hint, SMALL), HEADER + 21, hint, SMALL, MUTED);
		c.Image(left, EDIT_TOP, BrushStroke::SIDE, image, BrushStroke::SIDE, false);
	}
	// Cursor only. Keep the ring out of the exported image and off the controls.
	if (mHover == Action::Paint)
	{
		for (int i = 0; i <= mRadius; ++i)
		{
			const int j = int(std::lround(std::sqrt(double(mRadius * mRadius - i * i))));
			for (int dx : {i, -i})
				for (int dy : {j, -j})
				{
					const auto dot = [&](int x, int y) {
						if (x < HALF + MARGIN + 1 || x >= WIDTH - MARGIN - 1 ||
						    y < EDIT_TOP + 1 || y >= EDIT_TOP + BrushStroke::SIDE - 1) return;
						c.Fill(x, y, 1, 1, WHITE);
					};
					dot(mX + dx, mY + dy);
					dot(mX + dy, mY + dx);
				}
		}
	}
}

void Display::DrawHeader()
{
	auto& c = mCanvas;
	const int y = HEADER / 2;
	c.Fill(0, 0, WIDTH, HEADER, BAR);
	c.Fill(0, HEADER - 1, WIDTH, 1, LINE);
	// Three superimposed field planes form the single accent in the heading.
	for (int i = 0; i < 3; ++i)
	{
		const int top = y - 7 + i * 6;
		if (!i)
		{
			c.Line(19, top, 30, top - 5, ACCENT);
			c.Line(30, top - 5, 41, top, ACCENT);
		}
		for (int d = 0; d < 2; ++d)
		{
			c.Line(19, top + d, 30, top + 5 + d, ACCENT);
			c.Line(30, top + 5 + d, 41, top + d, ACCENT);
		}
	}
	c.Text(56, y - 1, mSource.title, Canvas::TITLE, WHITE);
	const int sep = 76 + Canvas::Width(mSource.title, Canvas::TITLE);
	c.Fill(sep, y - 10, 1, 20, LINE);
	c.Text(sep + 18, y, mSource.method, VALUE, WHITE);
	const std::string samples = Count(mSource.samples) + (mSource.setCamera || !mSource.cameras.empty() ? " SPLATS" : " QUERIES");
	// The comparison label includes its optional RGB refinement budget.
	const int sampleX = sep + 44 + Canvas::Width(mSource.method, VALUE);
	const std::string score = mSource.score ? mSource.score(mIndex) : Number(mSource.frames[mIndex].rmse, 6);
	const bool extra = !mSource.names[3].empty();
	const int start = WIDTH - 18 - (extra ? 216 : 108);
	const int sx = start - 26 - Canvas::Width(score, VALUE);
	const auto label = mSource.score ? mSource.scoreLabel : "RMSE";
	const int labelX = sx - 17 - Canvas::Width(label, SMALL);
	if (sampleX + Canvas::Width(samples, SMALL) < labelX - 20)
		c.Text(sampleX, y, samples, SMALL, MUTED);
	c.Text(labelX, y, label, SMALL, MUTED);
	c.Text(sx, y, score, VALUE, WHITE);
	if (mSource.probes)
	{
		const auto probes = Count(mSource.probes) + " PROBES";
		const int x = sampleX + 26 + Canvas::Width(samples, SMALL);
		if (x + Canvas::Width(probes, SMALL) < labelX - 20) c.Text(x, y, probes, SMALL, MUTED);
	}

	for (int i = 0; i < (extra ? 2 : 1); ++i)
	{
		const bool active = mView == (i ? FOURTH : COMPARE);
		const bool hover = mHover == (i ? Action::Fourth : Action::Compare);
		const int x = start + i * 108;
		const uint32_t ink = active || hover ? WHITE : MUTED;
		c.Fill(x, y - 17, 108, 34, hover ? HOVER : active ? BUTTON : PANEL);
		if (active) c.Fill(x, y + 15, 108, 2, ACCENT);
		if (!i)
		{
			for (int k = 0; k < 3; ++k) Outline(c, x + 14 + k * 6, y - 6, 4, 12, ink);
		}
		else
		{
			Outline(c, x + 14, y - 6, 16, 12, ink);
			c.Line(x + 16, y + 2, x + 20, y - 2, ink);
			c.Line(x + 20, y - 2, x + 25, y + 3, ink);
			c.Fill(x + 25, y - 3, 2, 2, ink);
		}
		c.Text(x + 39, y, i ? mSource.names[3] : "Compare", LABEL, ink);
	}
}

void Display::DrawPanel(int x, int width, View view)
{
	auto& c = mCanvas;
	const size_t k = size_t(view - FIRST);
	auto& image = mImages[k];
	if (image.empty()) image = mSource.render(mIndex, view);
	const bool focus = mView != COMPARE;
	const Action buttons[] = {Action::First, Action::Second, Action::Third, Action::Fourth};
	const bool hover = mHover == (focus ? Action::Compare : buttons[k]);
	const auto& map = mSource.maps[k];
	c.Fill(x, HEADER, width, FOOT - HEADER, PANEL);
	if (hover) c.Fill(x, HEADER, width, 42, BAR);
	if (x) c.Fill(x, HEADER, 1, FOOT - HEADER, LINE);
	c.Text(x + 19, HEADER + 21, "0" + std::to_string(view), SMALL, hover ? ACCENT : MUTED);
	c.Text(x + 46, HEADER + 21, mSource.names[k], LABEL, WHITE);
	// The two diagonal corners double as the panel focus control.
	const int right = x + width - 31, y = HEADER + 15;
	if (focus)
		c.Text(right - 91, y + 6, "BACK TO ALL", SMALL, hover ? ACCENT : MUTED);
	for (int i : {0, 1})
	{
		const int d = i ? 1 : -1;
		const int px = right + (i ? 12 : 0), py = y + (i ? 0 : 12);
		const auto color = hover ? ACCENT : MUTED;
		c.Line(px, py, px - d * 5, py, color);
		c.Line(px, py, px, py + d * 5, color);
		c.Line(px, py, px - d * 5, py + d * 5, color);
	}
	const bool imageView = mSource.setCamera || !mSource.cameras.empty();
	// Keep the calibrated comparison at 1:1 so the visible samples match
	// the PSNR and SSIM inputs exactly on the native canvas.
	const int side = !mSource.cameras.empty() && mSource.side <= FIELD - 2 ? mSource.side :
	                 (imageView ? FIELD - 2 : FIELD - 32);
	const int left = x + (width - side) / 2;
	c.Image(left, HEADER + 42 + (FIELD - side) / 2, side, image, mSource.side, imageView);
	if (!map && mSource.caption)
	{
		const auto text = mSource.caption(mIndex, view);
		c.Text(x + (width - Canvas::Width(text, SMALL)) / 2, FOOT - 23, text, SMALL, MUTED);
	}
	if (map)
	{
		const int mid = x + width / 2, cy = FOOT - 23;
		const auto low = Number(map->low), high = Number(map->high);
		c.Text(mid - 104 - Canvas::Width(low, SMALL), cy, low, SMALL, MUTED);
		c.Text(mid + 104, cy, high, SMALL, MUTED);
		for (int i = 0; i < 184; ++i)
			c.Fill(mid - 92 + i, cy - 3, 1, 6, map->ColorAt(map->low + i / 183.0 * (map->high - map->low)));
	}
}

void Display::DrawPlayback()
{
	auto& c = mCanvas;
	const int y = FOOT + TRANSPORT / 2;
	c.Fill(0, FOOT, WIDTH, TRANSPORT, BAR);
	c.Fill(0, FOOT, WIDTH, 1, LINE);
	const Action buttons[] = {Action::Restart, Action::Previous, Action::Play, Action::Next};
	const int left[] = {18, 56, 94, 140};
	for (int i = 0; i < 4; ++i)
	{
		const bool hover = mHover == buttons[i];
		c.Fill(left[i], y - 17, i == 2 ? 44 : 36, 34,
		       i == 2 ? (hover ? 0xffffbe79 : ACCENT) : (hover ? HOVER : BUTTON));
	}
	c.Fill(29, y - 6, 2, 13, WHITE);
	Triangle(c, 38, y, -1, WHITE);
	for (int x : {74, 158})
	{
		const int dir = x == 74 ? -1 : 1;
		for (int j = 0; j < 2; ++j)
		{
			c.Line(x - dir * 3 + j, y - 6, x + dir * 3 + j, y, WHITE);
			c.Line(x + dir * 3 + j, y, x - dir * 3 + j, y + 6, WHITE);
		}
	}
	if (mPlaying)
	{
		c.Fill(110, y - 6, 4, 13, BAR);
		c.Fill(118, y - 6, 4, 13, BAR);
	}
	else Triangle(c, 116, y, 1, BAR);

	const size_t count = mSource.frames.size();
	const std::string index = std::to_string(mIndex + 1) + " / " + std::to_string(count);
	c.Text(192 + (78 - Canvas::Width(index, SMALL)) / 2, y, index, SMALL, WHITE);
	const int thumb = TRACK_LEFT + int((TRACK_RIGHT - TRACK_LEFT) * mIndex / (count - 1));
	c.Fill(TRACK_LEFT, y - 2, TRACK_RIGHT - TRACK_LEFT, 4, HOVER);
	c.Fill(TRACK_LEFT, y - 2, thumb - TRACK_LEFT, 4, ACCENT);
	c.Fill(thumb - 3, y - 9, 7, 18, mHover == Action::Seek ? WHITE : ACCENT);
	const std::string t = !mSource.cameras.empty() ? "VIEW  " + mSource.cameras[mIndex] :
	                      "t  " + Number(mSource.frames[mIndex].time) + " / " + Number(mSource.frames.back().time);
	c.Text(WIDTH - 19 - Canvas::Width(t, SMALL), y, t, SMALL, WHITE);
}

void Display::DrawStatus()
{
	auto& c = mCanvas;
	const int top = Height() - STATUS, y = top + STATUS / 2;
	c.Fill(0, top, WIDTH, STATUS, PANEL);
	c.Fill(0, top, WIDTH, 1, LINE);
	const auto settings = std::to_string(mSource.workers) + (mSource.workers == 1 ? " CPU THREAD    " : " CPU THREADS    ") +
	                      Count(mSource.walks) + (mSource.walks == 1 ? " WALK" : " WALKS") +
	                      (mSource.probes ? " / PROBE" : " / POINT") + "    SEED " + std::to_string(mSource.seed);
	if (mSource.paint)
	{
		c.Text(MARGIN, y, "1 - 4   Color", LABEL, WHITE);
		c.Text(162, y, "Z   Undo stroke", LABEL, WHITE);
		const auto info = Count(mSource.samples) + " SPLATS     " + std::to_string(mSource.workers) +
		                  (mSource.workers == 1 ? " CPU THREAD" : " CPU THREADS");
		c.Text(426, y, info, SMALL, MUTED);
	}
	else c.Text(19, y, settings, SMALL, MUTED);
	if (mSource.setCamera)
	{
		if (!mSource.paint) c.Text(526, y, "Drag to orbit    Scroll to zoom", LABEL, MUTED);
		c.Text(780, y, Number(mCamera.zoom, 2) + "x", SMALL, WHITE);
		Outline(c, WIDTH - 302, y - 10, 22, 20, LINE);
		c.Text(WIDTH - 294, y, "U", SMALL, WHITE);
		c.Text(WIDTH - 272, y, std::string("Up ") + mCamera.UpName(), LABEL, mHover == Action::CycleUp ? ACCENT : MUTED);
		Outline(c, WIDTH - 208, y - 10, 22, 20, LINE);
		c.Text(WIDTH - 200, y, "C", SMALL, WHITE);
		c.Text(WIDTH - 178, y, "Reset", LABEL, mHover == Action::Reset ? ACCENT : MUTED);
	}
	else if (!mSource.cameras.empty()) c.Text(575, y, "1 / 2 / 3 / 4  Focus view      0  Compare", LABEL, MUTED);
	else c.Text(651, y, "1 / 2 / 3  Focus view      0  Compare", LABEL, MUTED);
	Outline(c, WIDTH - 108, y - 10, 34, 20, LINE);
	c.Text(WIDTH - 101, y, "ESC", SMALL, WHITE);
	c.Text(WIDTH - 65, y, mSource.paint ? "Finish" : "Close", LABEL, mHover == Action::Close ? ACCENT : MUTED);
}

#include "PDEImage.h"
#include <MiniFB.h>
#include <array>
#include <chrono>
#include <cstdio>
#include <iomanip>
#include <sstream>
#include <string_view>
#ifdef _WIN32
#include <io.h>
#else
#include <unistd.h>
#endif

namespace
{
// MiniFB takes a pixel buffer. Draw the labels directly into it so viewing a
// solve needs no external fonts or platform-specific text drawing library.
constexpr int PANEL = 320, GAP = 16, WIDTH = 3 * PANEL + 4 * GAP, HEIGHT = 560;
constexpr int HEAT_HEIGHT = HEIGHT + 64;
constexpr uint32_t BACKGROUND = 0xff10161e, LINE = 0xff303c4b, WHITE = 0xfff1f5fb;
constexpr uint32_t MUTED = 0xffa6b6c9, MINT = 0xff61dfc1, GOLD = 0xffffbd76;

// Five bits per row, ordered as digits, uppercase letters and punctuation.
constexpr uint8_t GLYPHS[][7] = {
	{14,17,19,21,25,17,14}, {4,12,4,4,4,4,14}, {14,17,1,2,4,8,31}, {30,1,1,14,1,1,30},
	{2,6,10,18,31,2,2}, {31,16,16,30,1,1,30}, {6,8,16,30,17,17,14}, {31,1,2,4,8,8,8},
	{14,17,17,14,17,17,14}, {14,17,17,15,1,2,12},
	{14,17,17,31,17,17,17}, {30,17,17,30,17,17,30}, {15,16,16,16,16,16,15},
	{30,17,17,17,17,17,30}, {31,16,16,30,16,16,31}, {31,16,16,30,16,16,16},
	{15,16,16,23,17,17,15}, {17,17,17,31,17,17,17}, {14,4,4,4,4,4,14},
	{7,2,2,2,2,18,12}, {17,18,20,24,20,18,17}, {16,16,16,16,16,16,31},
	{17,27,21,21,17,17,17}, {17,25,21,19,17,17,17}, {14,17,17,17,17,17,14},
	{30,17,17,30,16,16,16}, {14,17,17,17,21,18,13}, {30,17,17,30,20,18,17},
	{15,16,16,14,1,1,30}, {31,4,4,4,4,4,4}, {17,17,17,17,17,17,14},
	{17,17,17,17,17,10,4}, {17,17,17,21,21,21,10}, {17,17,10,4,10,17,17},
	{17,17,10,4,4,4,4}, {31,1,2,4,8,16,31},
	{0,0,0,0,0,6,6}, {0,0,0,31,0,0,0}, {0,4,4,31,4,4,0}
};

void Fill(std::vector<uint32_t>& frame, int x, int y, int w, int h, uint32_t color)
{
	for (int row = y; row < y + h; ++row)
		std::fill_n(frame.begin() + row * WIDTH + x, w, color);
}

void Label(std::vector<uint32_t>& frame, int x, int y, std::string_view text, uint32_t color, int scale = 2)
{
	constexpr std::string_view alphabet = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ.-+";
	for (const char ch : text)
	{
		const auto index = alphabet.find(ch);
		if (index != std::string_view::npos)
			for (int row = 0; row < 7; ++row)
				for (int col = 0; col < 5; ++col)
					if (GLYPHS[index][row] & (16 >> col))
						Fill(frame, x + col * scale, y + row * scale, scale, scale, color);
		x += 6 * scale;
	}
}

std::string Number(double value, int precision = 6)
{
	std::ostringstream out;
	out << std::uppercase << std::setprecision(precision) << value;
	return out.str();
}
} // namespace

std::vector<uint32_t> PDEImage::RenderComparison(double duration, bool playing) const
{
	const bool animated = duration > 0;
	const bool finished = mTime == duration;
	std::vector<uint32_t> frame(WIDTH * (animated ? HEAT_HEIGHT : HEIGHT), BACKGROUND);
	const char* metrics[] = {animated && !finished ? "FRAME RMSE" : "FINAL RMSE", "MEAN ABS ERROR", "MAX ABS ERROR"};
	const double values[] = {mRMSE, mMeanError, mMaxError};
	const char* estimate = mResult.startsOnly.empty() ? "WOS ESTIMATE" : "WOP ESTIMATE";
	const char* labels[] = {animated ? estimate : "ESTIMATE", "EXACT SOLUTION", "ABSOLUTE ERROR"};
	const uint32_t accents[] = {MINT, WHITE, GOLD};
	const int side = mSlice.size;

	Fill(frame, GAP, 86, WIDTH - 2 * GAP, 1, LINE);
	for (int i = 0; i < 3; ++i)
	{
		const int left = GAP + i * (PANEL + GAP);
		const View view = static_cast<View>(ESTIMATE + i);
		Label(frame, left, 18, metrics[i], MUTED);
		Label(frame, left, 46, Number(values[i]), accents[i], 3);
		Fill(frame, left, 101, 26, 26, accents[i]);
		Label(frame, left + 8, 107, std::to_string(i + 1), BACKGROUND);
		Label(frame, left + 38, 107, labels[i], WHITE);

		// Sample each panel at the same pixel centers. The number keys
		// show the original grid, including details lost in a small panel.
		const auto pixels = RenderField(view);
		for (int y = 0; y < PANEL; ++y)
			for (int x = 0; x < PANEL; ++x)
			{
				const int row = (2 * y + 1) * side / (2 * PANEL);
				const int col = (2 * x + 1) * side / (2 * PANEL);
				frame[(138 + y) * WIDTH + left + x] = pixels[row * side + col];
			}

		const bool error = view == ABS_ERROR;
		const Range range = error ? Range{0, mErrorScale} : mSharedRange;
		for (int x = 0; x < PANEL; ++x)
		{
			double t = double(x) / (PANEL - 1);
			if (range.low == range.high)
				t = error ? 0.0 : 0.5;
			Fill(frame, left + x, 470, 1, 6, GetColor(t, error));
		}
		Label(frame, left, 487, Number(range.low, 4), MUTED);
		const auto high = Number(range.high, 4);
		Label(frame, left + PANEL - int(high.size()) * 12 + 2, 487, high, MUTED);
	}
	Fill(frame, GAP, 516, WIDTH - 2 * GAP, 1, LINE);
	Label(frame, GAP, 531, "1-3 ENLARGE    0 COMPARE    ESC CLOSE", MUTED);
	const auto size = std::to_string(side) + " X " + std::to_string(side);
	Label(frame, WIDTH - GAP - int(size.size()) * 12 + 2, 531, size, WHITE);
	if (animated)
	{
		const int track = WIDTH - 2 * GAP;
		const int position = int(std::round((track - 6) * mTime / duration));
		Fill(frame, GAP, 564, track, 4, LINE);
		Fill(frame, GAP, 564, position, 4, MINT);
		Fill(frame, GAP + position, 560, 6, 12, WHITE);
		Label(frame, GAP, 588, finished ? "FINISHED" : (playing ? "PLAYING" : "PAUSED"), MINT);
		Label(frame, 142, 588, "T " + Number(mTime, 4) + " OF " + Number(duration, 4), WHITE);
		Label(frame, 494, 588, "SPACE PLAY-PAUSE  LEFT RIGHT STEP  R REPLAY", MUTED);
	}
	return frame;
}

void PDEImage::Show(const std::string& title, const std::vector<PDEImage>& frames)
{
	// Redirected answers are used by tests and unattended runs.
#ifdef _WIN32
	if (!_isatty(_fileno(stdin)))
#else
	if (!isatty(fileno(stdin)))
#endif
		return;

	if (frames.empty())
		return;
	const int last = static_cast<int>(frames.size()) - 1;
	const double duration = last ? frames.back().mTime : 0.0;
	const int panelHeight = last ? HEAT_HEIGHT : HEIGHT;
	const auto caption = "PDESolver - " + title;
	auto* window = mfb_open_ex(caption.c_str(), WIDTH, panelHeight, MFB_WF_RESIZABLE);
	if (!window)
	{
		std::cerr << "Could not open the MiniFB preview.\n";
		return;
	}
	std::cout << "MiniFB: 1 estimate, 2 exact, 3 absolute error, 0 compare, Esc close." << std::endl;
	if (last)
		std::cout << "Space pauses or resumes. Left and Right step. R replays from time zero." << std::endl;
	View view = COMPARISON;
	std::vector<uint32_t> frame;
	std::array<uint8_t, MFB_KB_KEY_LAST + 1> previous{};
	unsigned lastWidth = 0, lastHeight = 0;
	int index = 0;
	bool playing = last > 0;
	// Playback uses wall time. The heat solver has already taken its own
	// stability-limited steps, independent of the monitor's refresh rate.
	using Clock = std::chrono::steady_clock;
	auto tick = Clock::now();
	const double interval = last ? std::max(1.0 / 30, 6.0 / last) : 0;
	do
	{
		const auto now = Clock::now();
		const auto* keys = mfb_get_key_buffer(window);
		const auto pressed = [&](int key) { return keys[key] && !previous[key]; };
		const auto oldView = view;
		const int oldIndex = index;
		const bool wasPlaying = playing;
		for (int i = 0; i <= 3; ++i)
			if (pressed(MFB_KB_KEY_0 + i))
				view = static_cast<View>(i);
		if (last)
		{
			if (pressed(MFB_KB_KEY_R) || (pressed(MFB_KB_KEY_SPACE) && index == last))
			{
				index = 0;
				playing = true;
				tick = now;
			}
			else if (pressed(MFB_KB_KEY_SPACE))
			{
				playing = !playing;
				tick = now;
			}
			else if (pressed(MFB_KB_KEY_LEFT) || pressed(MFB_KB_KEY_RIGHT))
			{
				playing = false;
				index = std::clamp(index + (pressed(MFB_KB_KEY_LEFT) ? -1 : 1), 0, last);
			}
			else if (playing && std::chrono::duration<double>(now - tick).count() >= interval)
			{
				++index;
				playing = index < last;
				tick = now;
			}
		}
		std::copy_n(keys, previous.size(), previous.begin());
		const auto& image = frames[index];
		if (frame.empty() || oldView != view || index != oldIndex || playing != wasPlaying)
		{
			frame = view == COMPARISON ? image.RenderComparison(duration, playing) : image.RenderField(view);
			const char* labels[] = {"", " - Estimate", " - Exact", " - Absolute error"};
			std::string status = caption + labels[view] + " - RMSE " + Number(image.mRMSE);
			if (last)
				status += " - t " + Number(image.mTime, 4) + " / " + Number(duration, 4);
			mfb_set_title(window, status.c_str());
		}
		const int width = view == COMPARISON ? WIDTH : image.mSlice.size;
		const int height = view == COMPARISON ? panelHeight : image.mSlice.size;
		const unsigned w = mfb_get_window_width(window), h = mfb_get_window_height(window);
		if (w && h && (w != lastWidth || h != lastHeight || oldView != view))
		{
			mfb_set_viewport_best_fit(window, width, height);
			lastWidth = w;
			lastHeight = h;
		}
		const auto state = mfb_update_ex(window, frame.data(), width, height);
		if (state != MFB_STATE_OK)
		{
			if (state != MFB_STATE_EXIT)
				std::cerr << "MiniFB could not display the field.\n";
			break;
		}
	} while (mfb_wait_sync(window));
}

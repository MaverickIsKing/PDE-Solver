#include "PDEImage.h"
#include <MiniFB.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdio>
#include <sstream>
#ifdef _WIN32
#include <io.h>
#else
#include <unistd.h>
#endif

// Join the three fields without drawing anything over the samples.
std::vector<uint32_t> PDEImage::RenderComparison() const
{
	const int side = mSlice.size;
	std::vector<uint32_t> pixels(3 * side * side);
	for (int col = 0; col < 3; ++col)
	{
		const auto field = RenderField(static_cast<View>(ESTIMATE + col));
		for (int row = 0; row < side; ++row)
			std::copy_n(field.data() + row * side, side, pixels.data() + (3 * row + col) * side);
	}
	return pixels;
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
	const bool compare = !frames.front().mExact.empty();
	auto* window = mfb_open_ex(title.c_str(), compare ? 960 : 480, compare ? 320 : 480, MFB_WF_RESIZABLE);
	if (!window)
	{
		std::cerr << "Could not open the MiniFB preview.\n";
		return;
	}
	std::cout << (compare ? "MiniFB: 1 estimate, 2 exact, 3 absolute error, 0 compare, Esc close."
	                      : "MiniFB: estimate only, Esc close.") << std::endl;
	if (last)
		std::cout << "Space pauses or resumes. Left and Right step. R replays from time zero." << std::endl;
	View view = compare ? COMPARISON : ESTIMATE;
	std::vector<uint32_t> frame;
	std::array<uint8_t, MFB_KB_KEY_LAST + 1> previous{};
	unsigned lastWidth = 0, lastHeight = 0;
	int index = 0;
	bool playing = last > 0;
	// Playback speed is independent of the simulated time interval.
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
		for (int i = 0; compare && i <= 3; ++i)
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
		const bool changed = frame.empty() || oldView != view || index != oldIndex;
		if (changed)
			frame = view == COMPARISON ? image.RenderComparison() : image.RenderField(view);
		if (changed || playing != wasPlaying)
		{
			const char* views[] = {"Estimate | Exact | Absolute error", "Estimate", "Exact", "Absolute error"};
			std::ostringstream status;
			status << title;
			if (compare)
				status << "  RMSE " << image.mRMSE;
			if (last)
			{
				status << "  t " << image.mTime << "/" << duration;
				if (!playing && index != last)
					status << " (paused)";
			}
			status << "  " << views[view];
			mfb_set_title(window, status.str().c_str());
		}
		const int height = image.mSlice.size;
		const int width = view == COMPARISON ? 3 * height : height;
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

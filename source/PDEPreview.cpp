#include "PDEPreview.h"
#include <MiniFB.h>
#include <array>
#include <chrono>
#include <cstdio>
#include <iostream>
#include <utility>
#ifdef _WIN32
#include <io.h>
#else
#include <unistd.h>
#endif

bool PDEPreview::Available()
{
	// A pipe or redirected input is an unattended run.
#ifdef _WIN32
	return _isatty(_fileno(stdin)) != 0;
#else
	return isatty(fileno(stdin)) != 0;
#endif
}

namespace
{
using Action = Display::Action;
struct Shortcut { int key; Action action; };
constexpr Shortcut shortcuts[] = {
	{MFB_KB_KEY_0, Action::Compare}, {MFB_KB_KEY_1, Action::First}, {MFB_KB_KEY_2, Action::Second},
	{MFB_KB_KEY_3, Action::Third}, {MFB_KB_KEY_4, Action::Fourth},
	{MFB_KB_KEY_Z, Action::Undo}, {MFB_KB_KEY_R, Action::Restart}, {MFB_KB_KEY_SPACE, Action::Play},
	{MFB_KB_KEY_LEFT, Action::Previous}, {MFB_KB_KEY_RIGHT, Action::Next},
	{MFB_KB_KEY_A, Action::Left}, {MFB_KB_KEY_D, Action::Right},
	{MFB_KB_KEY_W, Action::Up}, {MFB_KB_KEY_S, Action::Down},
	{MFB_KB_KEY_EQUAL, Action::Closer}, {MFB_KB_KEY_KP_ADD, Action::Closer},
	{MFB_KB_KEY_MINUS, Action::Further}, {MFB_KB_KEY_KP_SUBTRACT, Action::Further},
	{MFB_KB_KEY_U, Action::CycleUp}, {MFB_KB_KEY_C, Action::Reset}, {MFB_KB_KEY_ESCAPE, Action::Close}
};

// Map the native cursor through MiniFB's actual letterboxed viewport.
// Exclude the bars so resizing never moves buttons away from hit targets.
void ReadPointer(mfb_window* window, Display& display)
{
	unsigned left, top, width, height;
	mfb_get_drawable_bounds(window, &left, &top, &width, &height);
	const auto x = int64_t(mfb_get_mouse_x(window)) - left;
	const auto y = int64_t(mfb_get_mouse_y(window)) - top;
	const bool inside = x >= 0 && y >= 0 && x < width && y < height;
	const bool down = mfb_get_mouse_button_buffer(window)[MFB_MOUSE_LEFT] != 0;
	display.Pointer(inside ? int(x * display.Width() / width) : -1,
	                inside ? int(y * display.Height() / height) : -1, inside && down,
	                inside ? mfb_get_mouse_scroll_y(window) : 0);
}
} // namespace

void PDEPreview::Show(Display::Source source)
{
	if (!Available()) return;
	const bool camera = bool(source.setCamera);
	if (source.paint)
		std::cout << "Drag on the right to paint. Scroll there to resize. 1-4 color, Z undo, Esc finish.\n"
		          << "Drag on the left to orbit. Scroll there to zoom. C resets the view.\n";
	else
		std::cout << "MiniFB: click a heading to focus a view, 0 compare, 1 " << source.names[0]
		          << ", 2 " << source.names[1] << ", 3 " << source.names[2] << ", Esc close.\n";
	if (!source.names[3].empty()) std::cout << "4 " << source.names[3] << ". ";
	if (camera && !source.paint)
		std::cout << "Drag or use WASD to orbit. Scroll or +/- to zoom. U cycles up axes. C resets.\n";
	Display display(std::move(source));
	if (display.Animated())
		std::cout << "Space pauses or resumes. Left and Right step. R replays. Drag the timeline to seek.\n";
	std::cout << std::flush;

	std::string title = display.Title();
	auto* window = mfb_open_ex(title.c_str(), display.Width(), display.Height(), MFB_WF_RESIZABLE);
	if (!window)
	{
		std::cerr << "Could not open the MiniFB preview.\n";
		return;
	}
	using Clock = std::chrono::steady_clock;
	auto tick = Clock::now();
	std::array<uint8_t, MFB_KB_KEY_LAST + 1> previous{};
	unsigned lastWidth = 0, lastHeight = 0;
	try
	{
		do
		{
			const auto now = Clock::now();
			display.Advance(std::chrono::duration<double>(now - tick).count());
			tick = now;
			const unsigned w = mfb_get_window_width(window), h = mfb_get_window_height(window);
			if (w && h && (w != lastWidth || h != lastHeight))
			{
				mfb_set_viewport_best_fit(window, display.Width(), display.Height());
				lastWidth = w;
				lastHeight = h;
			}
			const auto* keys = mfb_get_key_buffer(window);
			for (const auto& s : shortcuts)
				if (keys[s.key] && !previous[s.key]) display.Execute(s.action);
			std::copy_n(keys, previous.size(), previous.begin());
			ReadPointer(window, display);
			if (display.Closed())
			{
				mfb_close(window);
				mfb_update_events(window);
				break;
			}
			const auto& frame = display.Draw();
			const auto nextTitle = display.Title();
			if (nextTitle != title)
			{
				title = nextTitle;
				mfb_set_title(window, title.c_str());
			}
			// MiniFB reads the buffer synchronously but its C API takes void*.
			const auto state = mfb_update_ex(window, const_cast<uint32_t*>(frame.data()), display.Width(), display.Height());
			if (state != MFB_STATE_OK)
			{
				if (state != MFB_STATE_EXIT) std::cerr << "MiniFB could not display the field.\n";
				break;
			}
		} while (mfb_wait_sync(window));
	}
	catch (...)
	{
		mfb_close(window);
		mfb_update_events(window);
		throw;
	}
}

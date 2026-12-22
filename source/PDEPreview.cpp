#include "PDEPreview.h"
#include <MiniFB.h>
#include <array>
#include <cstdio>
#include <iostream>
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
	{MFB_KB_KEY_1, Action::First}, {MFB_KB_KEY_2, Action::Second},
	{MFB_KB_KEY_3, Action::Third}, {MFB_KB_KEY_4, Action::Fourth},
	{MFB_KB_KEY_Z, Action::Undo}, {MFB_KB_KEY_E, Action::Erase}, {MFB_KB_KEY_M, Action::Mirror},
	{MFB_KB_KEY_I, Action::Inspect},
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
	const auto* keys = mfb_get_key_buffer(window);
	const auto scroll = mfb_get_mouse_scroll_y(window);
	display.Pointer(inside ? int(x * display.Width() / width) : -1,
	                inside ? int(y * display.Height() / height) : -1, down,
	                inside ? scroll : 0,
	                keys[MFB_KB_KEY_LEFT_SHIFT] || keys[MFB_KB_KEY_RIGHT_SHIFT]);
}
} // namespace

void PDEPreview::Show(Display& display)
{
	std::cout << "Drag on the right to paint. E erases the visible layer. Shift + erase selects all depths.\n"
	          << "Drag on the left to orbit. I inspects paths. Z undoes a stroke. Esc finishes editing.\n" << std::flush;
	auto* window = mfb_open_ex("WoP Brush  /  Gaussian editing", display.Width(), display.Height(), MFB_WF_RESIZABLE);
	if (!window)
		throw std::runtime_error("Could not open the MiniFB editor.");
	std::array<uint8_t, MFB_KB_KEY_LAST + 1> previous{};
	unsigned lastWidth = 0, lastHeight = 0;
	try
	{
		do
		{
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
			// MiniFB reads the buffer synchronously but its C API takes void*.
			const auto state = mfb_update_ex(window, const_cast<uint32_t*>(frame.data()), display.Width(), display.Height());
			if (state != MFB_STATE_OK)
			{
				if (state != MFB_STATE_EXIT) std::cerr << "MiniFB could not display the image.\n";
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

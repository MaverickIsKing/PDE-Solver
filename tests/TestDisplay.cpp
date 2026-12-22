#include "display/Display.h"
#include "TestChecks.h"
#include <iostream>
#include <limits>

int main()
try
{
	using Action = Display::Action;
	int renders = 0, cameraChanges = 0;
	Display::Source source;
	source.title = "Test";
	source.method = "WoP";
	source.frames = {{0, 0}, {1, 0.01}, {2, 0.02}};
	source.side = 8;
	source.maps[0] = source.maps[1] = ColorMap{0, 1};
	source.maps[2] = ColorMap{0, 0, true};
	source.render = [&](size_t frame, Display::View view) {
		++renders;
		return std::vector<uint32_t>(64, 0xff000000u | (uint32_t(frame) << 8) | uint32_t(view));
	};
	Display panel(source);
	auto click = [](Display& d, int x, int y) {
		d.Pointer(x, y, true, 0);
		d.Pointer(x, y, false, 0);
	};
	auto sample = [&](Display& d, int col) {
		return d.Draw()[250 * d.Width() + (2 * col + 1) * d.Width() / 6] & 0xffff;
	};
	Check(panel.Playing() && panel.Index() == 0 && panel.CurrentView() == Display::COMPARE,
	      "Heat should start playing in comparison mode");
	Check(sample(panel, 0) == 1 && sample(panel, 1) == 2 && sample(panel, 2) == 3 && renders == 3,
	      "The three comparison images are missing or out of order");
	panel.Execute(Action::Play);
	panel.Advance(100);
	Check(!panel.Playing() && panel.Index() == 0, "Time advanced while paused");
	click(panel, 515, 79);
	Check(panel.CurrentView() == Display::SECOND && sample(panel, 1) == 2 && renders == 3,
	      "Focus must reuse the cached field");
	panel.Execute(Action::Fourth);
	Check(panel.CurrentView() == Display::SECOND, "Slice selection entered a nonexistent view");
	panel.Execute(Action::Compare);
	click(panel, 157, panel.Height() - 72);
	Check(!panel.Playing() && panel.Index() == 1 && sample(panel, 0) == 257, "Next frame control failed");
	panel.Pointer(290, panel.Height() - 72, true, 0);
	panel.Pointer(panel.Width() - 215, panel.Height() - 72, true, 0);
	panel.Pointer(-1, -1, false, 0);
	Check(panel.Index() == 2 && !panel.Playing(), "Timeline drag failed");
	click(panel, 116, panel.Height() - 72);
	Check(panel.Index() == 0 && panel.Playing(), "Play after completion should replay");
	panel.Advance(30);
	Check(panel.Index() == 1, "Slow playback skipped a frame");
	panel.Advance(30);
	Check(!panel.Playing() && panel.Index() == 2 && panel.Title().find("0.02") != std::string::npos,
	      "Last frame and RMSE should stay visible");
	panel.Execute(Action::Restart);
	panel.Execute(Action::Previous);
	Check(panel.Index() == 0 && !panel.Playing(), "Stepping back from zero wrapped around");

	source.names[3] = "Original";
	source.frames = {{-1, 0}};
	source.setCamera = [&](Display::Camera) { ++cameraChanges; };
	Display scene(source);
	Check(!scene.Playing() && scene.Height() < panel.Height(), "Steady field offered a timeline");
	click(scene, scene.Width() - 50, 30);
	Check(scene.CurrentView() == Display::FOURTH && sample(scene, 1) == 4, "Original button failed");
	const auto before = scene.GetCamera();
	scene.Execute(Action::CycleUp);
	Check(scene.GetCamera().up == -2, "Up-axis control failed");
	scene.Pointer(250, 200, true, 0);
	scene.Pointer(260, 190, true, 0);
	scene.Pointer(265, 190, false, 1);
	scene.Draw();
	Check(cameraChanges == 1 && scene.GetCamera().yaw > before.yaw && scene.GetCamera().zoom > before.zoom,
	      "Camera updates failed to coalesce");
	for (int i = 0; i < 100; ++i)
	{
		scene.Execute(Action::Closer);
		scene.Execute(Action::Down);
	}
	Check(scene.GetCamera().pitch == -89 && scene.GetCamera().zoom == 3, "Unsafe orbit or zoom");
	click(scene, scene.Width() - 160, scene.Height() - 16);
	Check(scene.GetCamera().yaw == before.yaw && scene.GetCamera().zoom == before.zoom, "Reset failed");
	click(scene, scene.Width() - 160, 30);
	Check(scene.CurrentView() == Display::COMPARE, "Compare button failed");
	click(scene, scene.Width() - 50, scene.Height() - 26);
	Check(scene.Closed(), "Close control failed");

	source.frames = {{0, 0}, {0, 1}};
	ExpectError([&] { Display invalid(source); }, "Non-increasing playback times accepted");
	source.frames = {{-1, std::numeric_limits<double>::quiet_NaN()}};
	ExpectError([&] { Display invalid(source); }, "Non-finite error accepted");
	source.frames = {{-1, 0}};
	source.render = [](size_t, Display::View) { return std::vector<uint32_t>(2); };
	ExpectError([&] { Display invalid(source); invalid.Draw(); }, "Wrong pixel count accepted");
	Check(ColorMap{1, 1}.ColorAt(1) == 0xff15a498 && ColorMap{0, 0, true}.ColorAt(0) == 0xff1e2039,
	      "Constant field or zero error used the wrong palette");
	return 0;
}
catch (const std::exception& e)
{
	std::cerr << e.what() << '\n';
	return 1;
}

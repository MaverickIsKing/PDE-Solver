#include "GaussianBrush.h"
#include "GaussianCapture.h"
#include "TestChecks.h"
#include <iostream>
#include <set>

namespace
{
const PDESolver::Options options{PDESolver::WALK_ON_PROBES, BrushStroke::WALKS};
const BrushStroke dab{256, 256, 256, 256, 16, BrushStroke::PALETTE[0], true};

void Visibility()
{
	// A narrow rear Gaussian sits behind a wider, opaque one. Its
	// projected center coincides with the cursor but its peak T*alpha
	// never passes the visibility test. An inactive splat is also ignored.
	GaussianScene scene;
	scene.splats.resize(3);
	scene.splats[0].center.x = 1;
	scene.splats[0].scale = Vector3f(0.5f);
	scene.splats[1].center.x = -1;
	scene.splats[1].scale = Vector3f(0.003f);
	scene.splats[2].opacity = 0.01f;
	scene.harmonics.resize(9, Color(0.05f));
	GaussianBrush brush(scene, {}, 2);
	ExpectError([&] { brush.Paint(dab, options); }, "Painted before camera setup");
	const GaussianCamera camera{0, 0, 1};
	brush.SetCamera(camera);
	auto bad = dab;
	bad.x = BrushStroke::SIDE;
	ExpectError([&] { brush.Paint(bad, options); }, "Out-of-range paint accepted");
	bad = dab;
	bad.radius = 0;
	ExpectError([&] { brush.Paint(bad, options); }, "Zero radius accepted");
	Check(brush.Paint(dab, options) && brush.Rows().size() == 1, "Brush painted invisible layers");
	Check(brush.Colors()[0] != scene.splats[0].dc && brush.Colors()[1] == scene.splats[1].dc &&
	      brush.Colors()[2] == scene.splats[2].dc, "Occluded or inactive color changed");
	GaussianRenderer full(scene, BrushStroke::SIDE, 1);
	full.SetCamera(camera);
	Check(brush.Edited() == full.Render(brush.Colors()), "Large splat was clipped at tile edges");
	for (size_t i = 1; i <= 16; ++i)
	{
		auto next = dab;
		next.color = BrushStroke::PALETTE[i % 4];
		brush.Paint(next, options);
	}
	for (int i = 0; i < 16; ++i) Check(brush.Undo(), "Lost a recent stroke");
	Check(!brush.Undo() && brush.Changed(), "Forgot older edits after undo history filled");
	brush.SetCamera(camera);
	Check(brush.Edited() != brush.Original() && brush.Edited() == full.Render(brush.Colors()),
	      "Orbit discarded a committed edit");
}

void CheckModel(const std::filesystem::path& models, bool studio)
{
	std::vector<double> confidence;
	const auto scene = GaussianScene::LoadPLY(models / (studio ? "studio.ply" : "plane.ply"), &confidence);
	const GaussianCamera camera = studio ? GaussianCapture::STUDIO_CAMERA : GaussianCapture::PLANE_CAMERA;
	GaussianBrush brush(scene, confidence, 4);
	GaussianRenderer full(scene, BrushStroke::SIDE, 1);
	full.SetCamera(camera);
	brush.SetCamera(camera);
	Check(brush.Original() == full.RenderOriginal() && brush.Edited() == brush.Original(), "Wrong initial view");
	auto empty = dab;
	empty.x0 = empty.x = empty.y0 = empty.y = 0;
	Check(!brush.Paint(empty, options) && !brush.Undo(), "Background click changed the history");
	Check(brush.Paint(dab, options) && brush.Changed(), "Center brush missed the object");
	Check(brush.Rows().size() < scene.splats.size() / 50, "Brush selected too much of the graph");
	std::set<uint32_t> touched;
	for (auto row : brush.Rows()) touched.insert(brush.Graph().GetNodes()[row].splat);
	Check(touched.size() == brush.Rows().size(), "Multiple launches at a single selected splat");
	for (size_t i = 0; i < scene.splats.size(); ++i)
		if (!touched.count(uint32_t(i))) Check(brush.Colors()[i] == scene.splats[i].dc, "Changed an unselected splat");
	Check(brush.Edited() != brush.Original() && brush.Edited() == full.Render(brush.Colors()),
	      "Partial redraw differed from full compositing");
	const auto one = brush.Graph().QueryRGB(brush.Delta(), GaussianBrush::STRENGTH, options, brush.Rows(), 1);
	const auto exact = brush.Graph().ImplicitRGB(brush.Delta(), GaussianBrush::STRENGTH, 4);
	double error = 0;
	for (size_t i = 0; i < brush.Rows().size(); ++i)
	{
		const auto row = brush.Rows()[i];
		const auto id = brush.Graph().GetNodes()[row].splat;
		const auto rgb = Vector3d(scene.splats[id].BaseColor()) + one.estimate[i];
		const auto expected = (Color(glm::clamp(rgb, 0.0, 1.0)) - Color(0.5f)) / Gaussian::C0;
		Check(brush.Colors()[id] == expected, "Thread count changed the edit");
		const auto d = one.estimate[i] - exact[row];
		error += glm::dot(d, d);
	}
	Check(std::sqrt(error / (3 * brush.Rows().size())) < 0.015, "Inaccurate brush solve");
	// Extend the stroke, orbit, paint a second color and undo in reverse.
	auto drag = dab;
	drag.begin = false;
	drag.x += 43;
	drag.y -= 27;
	Check(brush.Paint(drag, options) && brush.Edited() == full.Render(brush.Colors()), "Fast drag left stale tiles");
	const auto previous = brush.Colors();
	auto pose = camera;
	pose.yaw += 4;
	brush.SetCamera(pose);
	full.SetCamera(pose);
	Check(brush.Edited() == full.Render(previous), "Edits did not follow the camera");
	auto next = dab;
	next.color = BrushStroke::PALETTE[1];
	Check(brush.Paint(next, options) && brush.Edited() == full.Render(brush.Colors()), "Stale tiles after orbit");
	Check(brush.Undo() && brush.Colors() == previous && brush.Edited() == full.Render(previous), "Wrong undo order");
	Check(brush.Undo() && !brush.Changed() && brush.Original() == brush.Edited(), "Drag did not undo as one stroke");
}

void Controls()
{
	Display::Source src;
	src.side = BrushStroke::SIDE;
	src.frames = {{-1, 0}};
	src.score = [](size_t) { return "Ready"; };
	src.render = [](size_t, Display::View) { return std::vector<uint32_t>(512 * 512, 0xff323232u); };
	src.setCamera = [](Display::Camera) {};
	std::vector<BrushStroke> strokes;
	src.paint = [&](const BrushStroke& s) { strokes.push_back(s); return true; };
	ExpectError([&] { Display invalid(src); }, "An editor without undo was accepted");
	int undos = 0;
	src.undo = [&] { ++undos; return true; };
	Display panel(src);
	panel.Draw();
	panel.Execute(Display::Action::Third);
	panel.Pointer(864, 356, false, 1);
	panel.Pointer(864, 356, true, 0);
	panel.Pointer(864, 356, true, 0);
	panel.Pointer(880, 362, true, 0);
	panel.Pointer(200, 200, true, 0);
	panel.Pointer(880, 362, true, 0);
	panel.Pointer(880, 362, false, 0);
	Check(strokes.size() == 2 && strokes[0].begin && !strokes[1].begin && strokes[0].color == BrushStroke::PALETTE[2]
	      && strokes[0].radius == 18 && strokes[0].x == 256 && strokes[0].y == 256 &&
	      strokes[1].x0 == strokes[0].x && strokes[1].y == 262, "Incorrect mouse or brush mapping");
	panel.Execute(Display::Action::Undo);
	panel.Pointer(1080, 24, true, 0);
	panel.Pointer(1080, 24, false, 0);
	Check(undos == 2, "Undo shortcut or button failed");
	const auto initial = panel.GetCamera();
	panel.Pointer(55, 150, true, 0);
	panel.Pointer(145, 150, true, 0);
	panel.Pointer(145, 150, false, 0);
	panel.Draw();
	Check(panel.GetCamera().yaw != initial.yaw && strokes.size() == 2, "Orbit accidentally painted");
}
} // namespace

int main(int argc, char** argv)
try
{
	Check(argc == 2, "Pass the prepared model directory");
	Visibility();
	Controls();
	CheckModel(argv[1], true);
	CheckModel(argv[1], false);
	return 0;
}
catch (const std::exception& e)
{
	std::cerr << e.what() << '\n';
	return 1;
}

#include "GaussianBrush.h"
#include "display/Display.h"
#include "TestChecks.h"
#include "BrushReference.h"
#include "BrushStatistics.h"
#include "GaussianSharing.h"

namespace
{
constexpr GaussianRGB::Options sampling{};
constexpr BrushStroke dab{256, 256, 256, 256, 16, BrushStroke::PALETTE[0], true};

void TwoNodes()
{
	GaussianScene scene;
	scene.splats.resize(2);
	scene.splats[1].center.x = 1;
	GaussianGraph graph(scene, {0.7, 1.3});
	Check(graph.Built() == 0, "Built the entire graph up front");
	GaussianRGB solver(graph);
	const auto w = graph.Get(0).degree * GaussianRGB::STRENGTH;
	Check(w > 0 && graph.Get(1).degree == graph.Get(0).degree, "Asymmetric edge");
	const double det = (0.7 + w) * (1.3 + w) - w * w;
	const Vector3d a(1, 0, 0), b(0, 0, 1);
	const auto result = solver.Query({0, 1}, {a, b}, sampling, 2);
	Check(glm::length(result.delta[0] - (0.7 * (1.3 + w) * a + 1.3 * w * b) / det) < 1e-12 &&
	      glm::length(result.delta[1] - (1.3 * (0.7 + w) * b + 0.7 * w * a) / det) < 1e-12,
	      "Two-site probe does not sum all internal bounces");
	const Study::Dab input{{0, 1}, {a, b}};
	const auto exact = Study::Reference(graph, 2).Solve(input);
	Check(Study::RMSE(result.delta, exact) < 1e-12 && result.paths == 2 * sampling.walks,
	      "Study reference or sampled path count failed the closed-form case");
	const auto ordinary = solver.Query(input.ids, input.source, {128, 77}, 2, GaussianRGB::Method::Independent).delta;
	Check(ordinary == solver.Query(input.ids, input.source, {128, 77}, 1, GaussianRGB::Method::Independent).delta && Study::RMSE(ordinary, exact) < 0.08,
	      "Conventional graph walk is inconsistent with the reference");
	const auto next = solver.Query({1}, {b}, sampling, 1);
	Check(next.paths == 128 && next.deposits == 128 &&
	      glm::length(next.delta[0] - 1.3 * (0.7 + w) * b / det) < 1e-12,
	      "An old donor leaked into the new stroke");
	graph.SetErased({0}, true);
	Check(graph.Active() == 1 && graph.Get(1).degree == 0, "Stale edge after erase");
	const auto isolated = solver.Query({1}, {b}, sampling, 1);
	Check(isolated.delta[0] == b && !isolated.paths, "Probe crossed a deleted vertex");
	ExpectError([&] { solver.Query({0}, {b}, sampling, 1); }, "Queried erased splat");
	graph.SetErased({0}, false);
	Check(graph.Active() == 2 && solver.Query({1}, {b}, sampling, 1).delta == next.delta,
	      "Undo changed the graph or left the old mask in the cache");
	ExpectError([&] { solver.Query({1, 1}, {a, b}, sampling, 1); }, "Duplicate selection accepted");
	ExpectError([&] { solver.Query({2}, {a}, sampling, 1); }, "Invalid query index accepted");
	ExpectError([&] { solver.Query({1}, {a}, {0}, 1); }, "Invalid walk budget accepted");
	ExpectError([&] { solver.Query({1}, {}, sampling, 1); }, "Missing source accepted");
	ExpectError([&] { graph.SetErased({0, 3}, true); }, "Out-of-range deletion accepted");
	Check(graph.Active() == 2, "Partially applied an invalid deletion");
}

void SharedNeighbor()
{
	// The two end sites have one common neighbor and no direct edge.
	// Every trajectory contributes once at the center. We can recover
	// both conditional means from the two unshared estimates.
	GaussianScene scene;
	scene.splats.resize(3);
	scene.splats[0].center.x = -1;
	scene.splats[2].center.x = 1;
	scene.splats[0].scale = scene.splats[2].scale = Vector3f(0.08f);
	GaussianGraph graph(scene, {0.2, 0.4, 0.6});
	Check(graph.Get(0).edges.size() == 1 && graph.Get(2).edges.size() == 1, "Invalid star graph");
	GaussianRGB solver(graph);
	using Method = GaussianRGB::Method;
	const Study::Dab input{{0, 2}, {{1, 0, 0}, {0, 0, 1}}};
	const auto plain = solver.Query(input.ids, input.source, sampling, 2, Method::Probes);
	GaussianRGB::Routes routes;
	const auto shared = solver.Query(input.ids, input.source, sampling, 2, Method::Shared, &routes);
	const auto usage = GaussianSharing::Recipients(graph, input.ids, routes, sampling.walks);
	Check(usage.links == 2 * shared.paths && usage.multiple == shared.paths && usage.Quantile(0.5) == 2 &&
	      shared.deposits == shared.paths, "Did not share each trajectory with exactly two estimates");
	Vector3d mean(0);
	double stay[2];
	for (int i = 0; i < 2; ++i)
	{
		const auto& node = graph.Get(input.ids[i]);
		stay[i] = node.mass / (node.mass + GaussianRGB::STRENGTH * node.degree);
		mean += 0.5 * (plain.delta[i] - stay[i] * input.source[i]) / (1 - stay[i]);
	}
	for (int i = 0; i < 2; ++i)
		Check(glm::length(shared.delta[i] - stay[i] * input.source[i] - (1 - stay[i]) * mean) < 1e-12,
		      "The shared value disagrees with the mean of the independent probe estimates");

	// A path can visit several sites requested by the same output.
	const auto end = GaussianRGB::END;
	const auto counted = GaussianSharing::Recipients(graph, {0, 1, 2}, {{1, 0, 1, end}, {0, 2, 1, 0, end}, {1, end}}, 1);
	Check(counted.links == 8 && counted.firstLinks == 5 && counted.multiple == 3,
	      "Repeated visits inflated the recipient count");
}

void SampleMean()
{
	GaussianScene scene;
	scene.splats.resize(5);
	for (int i = 0; i < 5; ++i) scene.splats[i].center.x = float(i) / 2;
	GaussianGraph graph(scene, {0.2, 1.0, 0.5, 2.0, 0.1});
	GaussianRGB solver(graph);
	const Study::Dab input{{0, 2, 3, 4}, {{0.5, 0, 0.1}, {-0.4, 0.6, 0}, {0, 0.5, 1}, {0, 0.2, -1}}};
	const auto exact = Study::Reference(graph, 1).Solve(input);
	using Method = GaussianRGB::Method;
	for (auto method : {Method::Independent, Method::Probes, Method::Shared})
	{
		Study::RGB mean(input.ids.size(), Vector3d(0));
		constexpr int trials = 512;
		for (uint64_t seed = 1; seed <= trials; ++seed)
		{
			const auto sample = solver.Query(input.ids, input.source, {128, seed}, 1, method);
			for (size_t i = 0; i < mean.size(); ++i) mean[i] += sample.delta[i] / double(trials);
		}
		Check(Study::RMSE(mean, exact) < 0.003, "Sample mean disagrees with the screened equation");
	}
}

void ProbeReplay()
{
	GaussianScene scene;
	for (int k = 0; k < 400; ++k)
	{
		Gaussian g;
		g.center = Vector3f(k % 20, k / 20, (k % 3) * 0.1f);
		scene.splats.push_back(g);
	}
	GaussianGraph graph(scene, {});
	GaussianRGB solver(graph);
	for (int j = 0; j < 18; ++j)
	{
		const GaussianRGB::Options options{j < 12 ? 64 : 70, j < 6 ? 1u : 2u};
		std::vector<uint32_t> ids;
		std::vector<Vector3d> delta;
		for (int k = 0; k < 30; ++k)
		{
			ids.push_back(100 + j + k);
			delta.emplace_back((j - k) * 0.03, 0.3, 0.1);
		}
		GaussianRGB::Routes paths, reused;
		using Method = GaussianRGB::Method;
		const auto shared = solver.Query(ids, delta, options, 6, Method::Shared, &reused);
		const auto alone = solver.Query(ids, delta, options, 1, Method::Probes, &paths);
		const auto serial = solver.Query(ids, delta, options, 1);
		Check(shared.delta == serial.delta && shared.bytes == serial.bytes, "Scheduling changed the solution");
		Check(shared.paths == ids.size() * options.walks && shared.steps == alone.steps && paths == reused,
		      "Sharing altered a sampled trajectory");
		Check(shared.deposits >= shared.paths && shared.deposits <= shared.steps &&
		      shared.bytes > alone.bytes && !alone.deposits, "Invalid probe pool accounting");
	}
	for (uint32_t i = 0; i < graph.Size(); ++i)
		for (auto e : graph.Get(i).edges)
		{
			const auto& other = graph.Get(e.to).edges;
			Check(std::any_of(other.begin(), other.end(), [&](auto f) {
				return f.to == i && std::abs(f.weight - e.weight) < 1e-12;
			}), "Mutual neighbor graph was asymmetric");
		}
}

void Visibility()
{
	// A wide front splat hides a narrow one with the same projected center.
	GaussianScene scene;
	scene.splats.resize(3);
	scene.splats[0].center.x = 1;
	scene.splats[0].scale = Vector3f(0.5f);
	scene.splats[1].center.x = -1;
	scene.splats[1].scale = Vector3f(0.003f);
	scene.splats[1].dc = Color(-1, -1, 1);
	scene.splats[2].opacity = 0.01f;
	GaussianBrush brush(scene, {}, 3);
	ExpectError([&] { brush.Paint(dab, sampling); }, "Painted before setting camera");
	brush.SetCamera({0, 0, 1});
	Check(brush.Picks().size() == 1 && brush.Picks().front().id == 0, "Picked through an occluder");
	auto erase = dab;
	erase.erase = true;
	Check(brush.Paint(erase, sampling) && brush.Removed() == 1 && !brush.LastSolve().paths,
	      "Eraser ran the color solver or hit a hidden splat");
	erase.begin = false;
	Check(!brush.Paint(erase, sampling) && brush.Removed() == 1, "Dragged into a hidden layer");
	Check((brush.Edited()[256 * 512 + 256] & 255) > 50, "Erasing failed to uncover the back surface");
	erase.begin = true;
	Check(brush.Paint(erase, sampling) && brush.Removed() == 2, "Second stroke missed revealed layer");
	Check(brush.Undo() && brush.Undo() && !brush.Changed() && brush.Original() == brush.Edited(),
	      "Undo failed to restore coverage");
	erase.through = true;
	Check(brush.Paint(erase, sampling) && brush.Removed() == 3 && brush.Graph().Active() == 0,
	      "Through erase missed a projected center");
	Check(brush.Undo() && !brush.Undo() && brush.Original() == brush.Edited(), "Through erase was not atomic");
}

void Mirror()
{
	GaussianScene scene;
	for (Vector3f p : {Vector3f(0, -0.6, -0.8), Vector3f(0, -0.6, 0.8), Vector3f(0, 0.6, 0)})
	{
		Gaussian g;
		g.center = p;
		g.scale = Vector3f(0.05f);
		scene.splats.push_back(g);
		for (int k = 0; k < 3; ++k) scene.harmonics.push_back(Color(0.25f));
	}
	const OrbitCamera camera{0, 23, 1};
	GaussianBrush brush(scene, {}, 4);
	brush.SetCamera(camera, true);
	const auto& picks = brush.Picks();
	const auto it = std::find_if(picks.begin(), picks.end(), [](auto p) { return p.id == 2; });
	Check(picks.size() == 3 && it != picks.end() && it->y < 200, "Wrong planar mirror picking");
	const auto check = [&] {
		GaussianRenderer full(scene, 512, 1);
		full.SetCamera(camera, true);
		full.PrepareEditing(brush.Colors(), brush.Graph().Erased());
		Check(full.Render(brush.Colors()) == brush.Edited(), "Stale tiles in mirror view");
		const auto& a = brush.Original();
		const auto& b = brush.Edited();
		const auto half = a.size() / 2;
		Check(!std::equal(a.begin(), a.begin() + half, b.begin()) &&
		      !std::equal(a.begin() + half, a.end(), b.begin() + half),
		      "Only one of the model and mirror changed");
	};
	BrushStroke stroke{it->x, it->y, it->x, it->y, 10, 0xffff0000, true};
	Check(brush.Paint(stroke, sampling), "Could not tint the reflected object");
	check();
	stroke.erase = true;
	Check(brush.Paint(stroke, sampling) && brush.Removed() == 1, "Mirror erasure missed its source");
	check();
	Check(brush.Undo() && brush.Changed() && !brush.Removed(), "Undo failed to recover painted object");
	check();
	Check(brush.Undo() && brush.Edited() == brush.Original(), "Undo failed to restore mirror pixels");
}

void Editor(const std::filesystem::path& dir, bool studio)
{
	std::vector<double> confidence;
	const auto scene = GaussianScene::LoadPLY(dir / (studio ? "studio.ply" : "plane.ply"), &confidence);
	Check(confidence.size() == scene.splats.size(), "Model missing camera support");
	const auto pose = studio ? STUDIO_CAMERA : PLANE_CAMERA;
	GaussianBrush brush(scene, confidence, 6);
	Display display(brush, pose, sampling);
	using Action = Display::Action;
	Check(!brush.Changed() && !brush.Graph().Built(), "Initial camera touched graph rows");
	auto frame = display.Draw();
	Check(frame.size() == 1152 * 672, "Wrong editor canvas");
	display.Execute(Action::Second);
	display.Pointer(864, 356, true, 0);
	Check(brush.Changed() && brush.Edited() != brush.Original(), "The brush missed the example");
	const auto painted = brush.Edited();
	const auto usage = brush.Inspect();
	Check(usage.paths == brush.LastSolve().paths && usage.multiple && usage.links > usage.firstLinks,
	      "Path audit did not find secondary recipients");
	const auto normal = display.Draw();
	display.Execute(Action::Inspect);
	Check(display.Draw() != normal && brush.Edited() == painted && brush.Changed(),
	      "Inspection changed the edited image or failed to display");
	display.Execute(Action::Inspect);
	Check(display.Draw() == normal && brush.Edited() == painted, "Inspection did not close");
	display.Pointer(864, 356, false, 0);
	display.Execute(Action::Undo);
	display.Pointer(864, 356, true, 0);
	display.Pointer(864, 356, true, 0);
	Check(brush.Edited() == painted, "Stationary pointer accumulated paint");
	display.Pointer(870, 355, true, 0);
	Check(brush.LastSolve().deposits > brush.LastSolve().paths && brush.Graph().Built() < brush.Graph().Size() / 2,
	      "Brush did not collect intermediate visits");
	display.Pointer(870, 355, false, 0);
	Check(display.Draw() != frame, "Editor did not redraw");
	GaussianRenderer full(scene, 512, 1);
	full.SetCamera(pose);
	Check(brush.Edited() == full.Render(brush.Colors()), "Incremental update missed changes outside the cursor");
	display.Execute(Action::Right);
	Check(brush.Changed() && brush.Original() != full.RenderOriginal(), "Camera movement lost edit or held old image");
	display.Execute(Action::Reset);
	display.Execute(Action::Undo);
	Check(!brush.Changed() && brush.Original() == brush.Edited(), "Undo failed to restore a whole stroke");
	display.Pointer(516, 29, true, 0);
	display.Pointer(516, 29, false, 0);
	display.Pointer(864, 356, true, 0, true);
	display.Pointer(864, 356, false, 0);
	Check(brush.Removed() > 0, "Shift + erase did not select any splats");
	display.Execute(Action::Mirror);
	const auto original = brush.Original();
	Check(original != brush.Edited(), "Camera change restored erased splats");
	display.Execute(Action::Undo);
	Check(!brush.Changed() && brush.Edited() == original, "Undo in a different camera failed");
	display.Execute(Action::Close);
	Check(display.Closed(), "Finish ignored");
}
} // namespace

int main(int argc, char** argv)
try
{
	Check(argc == 2, "Pass the model directory");
	Check(Study::Tail(4, 1) == 5.0 / 16 && Study::Tail(64, 0) == std::ldexp(1.0, -64),
	      "Incorrect exact binomial tail");
	Check(2 * Study::Tail(64, 21) <= 0.05 / 4 && 2 * Study::Tail(64, 22) > 0.05 / 4,
	      "Wrong rank for the simultaneous interval");
	Study::Pairs pairs;
	pairs.Add(2, 1);
	pairs.Add(1, 1);
	pairs.Add(1, 2);
	Check(pairs.wins == 1 && pairs.losses == 1 && Study::Median(pairs.ratios) == 1,
	      "Incorrect sign test tie handling");
	TwoNodes();
	SharedNeighbor();
	SampleMean();
	ProbeReplay();
	Visibility();
	Mirror();
	Editor(argv[1], false);
	Editor(argv[1], true);
	return 0;
}
catch (const std::exception& e)
{
	std::cerr << e.what() << '\n';
	return 1;
}

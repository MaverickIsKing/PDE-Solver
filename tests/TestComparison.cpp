#include "ComparisonImage.h"
#include "GaussianRenderer.h"
#include "SceneObject.h"
#include "TestChecks.h"
#include <set>

namespace
{
void CheckCamera()
{
	// Non-square pixel pitch and an off-center principal point must survive
	// both the forward projection and a ray through the projected sample.
	Camera camera;
	const Matrix3x3d r(0, 1, 0, -1, 0, 0, 0, 0, 1);
	camera.InitializePhoto(r, {1, 2, 10}, 720, 680, 135.4, 77.2);
	Vector3d p, dx, dy;
	const Vector3d world(-1, 0.25, 0);
	Check(camera.Project(world, p, dx, dy), "Missing calibration point");
	Check(glm::length(p - Vector3d(189.4, 145.2, 10)) < 1e-9, "Incorrect calibrated pixel");
	const auto ray = camera.GetRay(p.x, p.y);
	Check(glm::length(Vector3d(ray.d) - glm::normalize(world - camera.GetPosition())) < 1e-6, "Ray misses point");
	Check(glm::length(dx - Vector3d(0, -72, -5.4)) < 1e-9 &&
	      glm::length(dy - Vector3d(68, 0, -6.8)) < 1e-9, "Incorrect calibrated derivatives");
	Check(!camera.Project({0, 0, -11}, p, dx, dy), "Projection behind camera");
	ExpectError([&] { camera.InitializePhoto(-r, {1, 2, 10}, 1, 1, 0, 0); }, "Accepted mirrored extrinsics");
	ExpectError([&] { camera.InitializePhoto(r, {1, 2, 10}, 1, 0, 0, 0); }, "Accepted zero focal length");
}

void CheckScores()
{
	const std::vector<uint32_t> black(121, 0xff000000u), white(121, 0xffffffffu);
	const std::vector<float> full(121, 1), empty(121, 0);
	auto score = ImageScore::Compare(white, white, full, 11);
	Check(std::isinf(score.PSNR()) && std::abs(score.SSIM() - 1) < 1e-10, "Identical images differ");
	const auto contrast = ImageScore::Compare(black, white, empty, 11);
	Check(contrast.foreground == 121 && contrast.windows == 1 && contrast.PSNR() == 0 &&
	      std::abs(contrast.SSIM() - 0.0001 / 1.0001) < 1e-10, "Missed object or wrong SSIM constants");
	score.Add(contrast);
	Check(std::abs(score.PSNR() - 10 * std::log10(2.0)) < 1e-10, "PSNR was averaged in dB");
	auto spot = black;
	spot[60] = 0xffff0000u;
	const auto mask = ImageScore::Compare(black, spot, empty, 11);
	Check(mask.foreground == 1 && std::abs(mask.PSNR() - 10 * std::log10(3.0)) < 1e-10 &&
	      std::abs(mask.PSNR(true) - 10 * std::log10(363.0)) < 1e-10, "RGB or background weighting error");
	ExpectError([&] { ImageScore::Compare(black, {}, full, 11); }, "Accepted a missing reference");
}

void CheckFit()
{
	// One Gaussian and one reference pixel give an analytic A^T(y-Ax).
	GaussianScene scene;
	scene.splats.emplace_back().opacity = 0.6f;
	Camera camera;
	camera.InitializePhoto(Matrix3x3d(1), {0, 0, 3}, 1, 1, 0.5, 0.5);
	GaussianRenderer renderer(scene, 1, 1);
	renderer.SetProjection(camera);
	const auto gradient = renderer.BackProject({Color(0.75f)}, {Color(0.25f)});
	Check(gradient.size() == 1 && glm::length(gradient[0] - Vector4f(0.36f, 0.36f, 0.36f, 0.6f)) < 1e-6,
	      "Fit did not use the same transmittance as rendering");
	ExpectError([&] { renderer.BackProject({}, {Color(0)}); }, "Accepted incomplete training pixels");
	ExpectError([&] { GaussianGraph(scene, 1, GaussianGraph::Guidance::RESTORATION, {0}); },
	            "Accepted a zero fidelity weight");

	// A single probe covers both vertices. Its Green matrix should recover
	// the exact two-by-two screened system with unequal fidelity weights.
	scene.splats.emplace_back().center.x = 0.75f;
	const GaussianGraph graph(scene, 1, GaussianGraph::Guidance::RESTORATION, {2, 0.5});
	const double q = 0.35 * graph.GetNodes()[0].degree;
	Check(q > 0, "Missing two-node edge");
	const double exact[] = {0.5 * q / (1 + 2.5 * q), (1 + 0.5 * q) / (1 + 2.5 * q)};
	const auto ref = graph.ImplicitStep({0, 1}, 0.35);
	const auto walk = graph.SolveRGB({Vector3d(0), Vector3d(1)}, 0.35, {PDESolver::WALK_ON_PROBES, 8}, 2);
	for (size_t i = 0; i < 2; ++i)
		Check(std::abs(ref[i] - exact[i]) < 1e-10 && glm::length(walk.estimate[i] - Vector3d(exact[i])) < 1e-10,
		      "Weighted solve disagrees with the analytic solution");
}
} // namespace

int main(int argc, char** argv)
try
{
	using namespace GaussianCapture;
	Check(argc == 2, "Pass the studio directory");
	CheckCamera();
	CheckScores();
	CheckFit();
	const std::filesystem::path dir = argv[1];
	auto train = LoadViews(dir / "train.txt");
	auto validation = LoadViews(dir / "validation.txt");
	auto test = LoadViews(dir / "test.txt");
	Check(train.size() == 17 && validation.size() == 3 && test.size() == 6, "Incomplete capture");
	std::set<std::string> ids;
	for (const auto* group : {&train, &validation, &test})
		for (const auto& view : *group)
			Check(ids.insert(view.id).second && view.rgb.size() == SIZE * SIZE, "View overlap or wrong image size");

	SceneObject object(Vector3f(0), Vector3f(0), 1);
	object.CreatePrimitivesFromMesh((dir / "socket.obj").string(), false);
	train.resize(3);
	test.resize(2);
	const auto fit = Fit(object, 2048, train, 2);
	const auto serial = Fit(object, 2048, train, 1);
	Check(!fit.confidence.empty() && fit.confidence == serial.confidence, "Visibility depends on scheduling");
	for (size_t i = 0; i < fit.confidence.size(); ++i)
		Check(fit.scene.splats[i].dc == serial.scene.splats[i].dc && fit.confidence[i] >= 0.03 &&
		      fit.confidence[i] <= 10, "Invalid or nondeterministic training fit");
	const PDESolver::Options options{PDESolver::WALK_ON_PROBES, 32};
	const auto result = GaussianDenoise::Solve(fit.scene, 0.35, options, 2, fit.confidence);
	const auto single = GaussianDenoise::Solve(fit.scene, 0.35, options, 1, fit.confidence);
	Check(result.reference == single.reference && result.restored == single.restored && result.paths > 0,
	      "Thread-dependent color estimates");
	for (size_t i = 0; i < fit.confidence.size(); ++i)
		Check(result.input[i] == fit.scene.splats[i].dc, "Comparison changed the fitted input");
	ComparisonImage image(fit.scene, result, test, true, 2);
	auto source = image.Preview(options, 2);
	Check(source.cameras.size() == 2 && source.render(0, Display::THIRD)[0] == GaussianRenderer::Pack(test[0].rgb[0]),
	      "Missing calibrated comparison");
	Display display(source);
	Check(!display.Playing() && display.Index() == 0, "Camera comparison started playing");
	const auto start = display.Draw();
	display.Execute(Display::Action::Next);
	Check(display.Index() == 1 && display.Draw() != start, "Stale camera frame");
	display.Execute(Display::Action::Fourth);
	Check(display.CurrentView() == Display::FOURTH && !display.Draw().empty(), "No PCG view");
	source.cameras.pop_back();
	ExpectError([&] { Display invalid(source); }, "Mismatched camera labels were accepted");
	return 0;
}
catch (const std::exception& e)
{
	std::cerr << e.what() << '\n';
	return 1;
}

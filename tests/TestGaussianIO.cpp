#include "Camera.h"
#include "GaussianRenderer.h"
#include "TestChecks.h"
#include <fstream>

namespace fs = std::filesystem;

namespace
{
void CheckCamera()
{
	Camera camera;
	camera.Initialize({2, 1, -4}, {0, 0, 0}, {0, 1, 0}, glm::radians(50.0), 0.01, 500, 640, 480);
	Vector3d p, dx, dy;
	const Vector3d point(1.2, -0.1, 0.4);
	Check(camera.Project(point, p, dx, dy), "Missing camera projection");
	const auto ray = camera.GetRay(p.x, p.y);
	Check(glm::length(glm::normalize(point - Vector3d(ray.o)) - Vector3d(ray.d)) < 1e-6,
	      "Splat projection disagrees with the primary ray");
	for (int j = 0; j < 3; ++j)
	{
		Vector3d moved = point, q, a, b;
		moved[j] += 1e-6;
		camera.Project(moved, q, a, b);
		Check(std::abs((q.x - p.x) * 1e6 - dx[j]) < 0.0001 &&
		      std::abs((q.y - p.y) * 1e6 - dy[j]) < 0.0001, "Incorrect perspective Jacobian");
	}
	// Every ray of the virtual camera is the original ray reflected in
	// the floor, including off-axis rays whose handedness changes.
	const Vector3d n = glm::normalize(Vector3d(1, 2, 0)), pointOnPlane(0, -2, 0);
	const auto reflected = camera.Reflected(pointOnPlane, n);
	Check(glm::length(reflected.GetPosition() - pointOnPlane -
	                  glm::reflect(camera.GetPosition() - pointOnPlane, n)) < 1e-10,
	      "Virtual camera on wrong side of the floor");
	for (double x : {1.0, 320.0, 530.5})
		Check(glm::length(Vector3d(reflected.GetRay(x, 107).d) -
		                  glm::reflect(Vector3d(camera.GetRay(x, 107).d), n)) < 1e-6,
		      "Mirror ray disagrees with specular reflection");
	ExpectError([&] { camera.Reflected({}, Vector3d(0)); }, "Accepted a zero mirror normal");
	Check(!camera.Project({4, 2, -8}, p, dx, dy), "Point behind the camera was visible");
	ExpectError([&] { camera.Initialize({0, 0, 0}, {0, 1, 0}, {0, 1, 0}, 1, 1, 2, 1, 1); },
	            "Accepted degenerate camera axes");
}

void CheckPLY(const fs::path& work)
{
	const auto input = work / "sh-input.ply", output = work / "sh-output.ply";
	{
		// Deliberately nonstandard column order and an unrelated byte field.
		std::ofstream out(input, std::ios::binary);
		out << "ply\r\nformat ascii 1.0\r\nelement vertex 2\r\nproperty uchar label\r\n"
		    << "property float z\nproperty float x\nproperty double y\n";
		for (int i = 0; i < 3; ++i) out << "property float scale_" << i << '\n';
		for (int i = 0; i < 4; ++i) out << "property float rot_" << i << '\n';
		for (int i = 0; i < 3; ++i) out << "property float f_dc_" << i << '\n';
		out << "property float opacity\nproperty float conductivity\nproperty float boundary\n";
		for (int i = 0; i < 45; ++i) out << "property float f_rest_" << i << '\n';
		out << "end_header\n";
		for (int j = 0; j < 2; ++j)
		{
			out << "3 2 0 1 0 -0.69314718 -2 2 0 0 2 0.1 0.2 0.3 " << (j ? -100 : 100) << " 0.6 0.3";
			for (int k = 0; k < 45; ++k) out << ' ' << (k + 1) * 0.01;
			out << '\n';
		}
	}
	auto scene = GaussianScene::LoadPLY(input);
	const auto& g = scene.splats.front();
	Check(scene.splats.size() == 2 && g.center == Vector3f(0, 1, 2) && scene.Terms() == 15,
	      "Failed to decode ASCII property order");
	Check(g.Active() && !scene.splats.back().Active() && std::abs(g.scale.y - 0.5) < 1e-6 &&
	      g.conductivity == 0.6f && g.boundary == 0.3f, "Incorrect PLY activation");
	Check(std::abs(g.Covariance()[0][0] - 0.25) < 1e-6, "Quaternion order or scale activation is wrong");
	Check(glm::length(scene.harmonics[2] - Color(0.03f, 0.18f, 0.33f)) < 1e-6, "Incorrect SH channel packing");
	const auto direction = scene.DirectionalColor(0, {0, 0, 1});
	Check(glm::length(direction - (0.48860251f * scene.harmonics[1] + 0.63078314f * scene.harmonics[5] +
	                              0.74635266f * scene.harmonics[11])) < 1e-5, "SH evaluation mismatch");
	const std::vector<Color> dc{Color(0.2f), scene.splats[1].dc};
	scene.SavePLY(output, dc);
	const auto round = GaussianScene::LoadPLY(output);
	Check(round.harmonics == scene.harmonics && round.splats[0].dc == dc.front() && round.splats[1].dc == dc.back() &&
	      round.splats.front().logit == 100 && round.splats.back().logit == -100 &&
	      round.splats[0].boundary == g.boundary && round.splats[0].conductivity == g.conductivity,
	      "Binary PLY changed SH terms, opacity or graph properties");
	std::vector<double> confidence{3.0};
	GaussianScene::LoadPLY(output, &confidence);
	Check(confidence.empty(), "Unexpected confidence on an ordinary PLY");
	scene.SavePLY(output, dc, {0.5, 2});
	const auto weighted = GaussianScene::LoadPLY(output, &confidence);
	Check(confidence == std::vector<double>({0.5, 2}) && weighted.harmonics == scene.harmonics,
	      "Training confidence corrupted the PLY vertex layout");
	ExpectError([&] { scene.SavePLY(output, dc, {1}); }, "Partial confidence array accepted");
	ExpectError([&] { scene.SavePLY(output, dc, {0, 1}); }, "Zero confidence accepted");
	ExpectError([&] { scene.SavePLY(output, dc, {}, {1, 1}); }, "Empty PLY export accepted");
	ExpectError([&] { scene.SavePLY(output, dc, {}, {0}); }, "Partial deletion mask accepted");
	scene.harmonics[15] = Color(0.5f, 0.6f, 0.7f);
	scene.SavePLY(output, dc, {0.5, 2}, {1, 0});
	const auto survivor = GaussianScene::LoadPLY(output, &confidence);
	Check(survivor.splats.size() == 1 && survivor.splats[0].logit == -100 && survivor.splats[0].dc == dc[1] &&
	      confidence == std::vector<double>{2} && survivor.Terms() == 15 &&
	      std::equal(survivor.harmonics.begin(), survivor.harmonics.end(), scene.harmonics.begin() + 15),
	      "Erasing a splat shifted SH coefficients or confidence onto the wrong record");
	fs::resize_file(output, fs::file_size(output) - 1);
	ExpectError([&] { GaussianScene::LoadPLY(output); }, "Truncated binary PLY accepted");
	for (auto text : {"not a PLY", "ply\nformat ascii 1.0\nelement vertex 2\nproperty float x\nend_header\n",
	                  "ply\nformat binary_big_endian 1.0\nelement vertex 1\nend_header\n",
	                  "ply\nformat ascii 1.0\nelement vertex 2\nproperty float x\nproperty float x\nend_header\n"})
	{
		std::ofstream(output) << text;
		ExpectError([&] { GaussianScene::LoadPLY(output); }, "Invalid PLY header accepted");
	}
	scene.harmonics.pop_back();
	ExpectError([&] { scene.DirectionalColor(1, {0, 0, 1}); }, "Incomplete harmonic group accepted");
}

// The same stack fits in the visibility cache for a small image. At
// 1023 pixels, the center tile has to stream its hits during each render.
// Both paths must obey front-to-back alpha compositing at the center.
void CheckDenseTiles()
{
	GaussianScene scene;
	Gaussian g;
	g.scale = Vector3f(0.05f);
	g.opacity = 0.15f;
	g.dc = (Color(1, 0, 0) - Color(0.5f)) / Gaussian::C0;
	scene.splats.assign(32, g);
	for (float z : {-1.0f, 1.0f})
	{
		g.center.z = z;
		scene.splats.push_back(g);
	}
	const double coverage = 1 - std::pow(0.85, 32);
	for (int size : {65, 1023})
	{
		GaussianRenderer renderer(scene, size, 3);
		renderer.SetCamera({0, 0, 1});
		const auto center = (size * size) / 2;
		Check(std::abs(renderer.Coverage()[center] - coverage) < 1e-6,
		      "Dense tile dropped contributions or double-counted hits");
		const auto rgb = renderer.RenderOriginal()[center] & 0xffffff;
		Check(rgb == (uint32_t(coverage * 255 + 0.5) << 16), "Dense tile compositing mismatch");
	}
}

void CheckRenderer()
{
	GaussianScene scene;
	Gaussian g;
	g.center.x = 1;
	g.scale = Vector3f(0.12f, 0.14f, 0.4f);
	g.dc = (Color(1, 0, 0) - Color(0.5f)) / Gaussian::C0;
	scene.splats.push_back(g);
	g.center.x = -1;
	g.dc = (Color(0, 0, 1) - Color(0.5f)) / Gaussian::C0;
	scene.splats.push_back(g);
	GaussianRenderer renderer(scene, 65, 3);
	ExpectError([&] { renderer.RenderOriginal(); }, "Camera was never set");
	renderer.SetCamera({0, 0, 1});
	const auto front = renderer.RenderOriginal();
	const size_t mid = 32 * 65 + 32;
	Check(front.size() == 65 * 65 && (front[mid] & 0xff0000) > 0xf00000 && (front[mid] & 255) < 6,
	      "Back splat incorrectly occluded the front splat");
	auto mask = renderer.Coverage();
	Check(mask[mid] > 0.99f && mask[mid + 8] > mask[mid + 8 * 65] && mask.front() == 0,
	      "Projected ellipse orientation or coverage mismatch");
	GaussianRenderer serial(scene, 65, 1);
	serial.SetCamera({0, 0, 1});
	Check(front == serial.RenderOriginal(), "Renderer depends on scheduling");
	renderer.SetCamera({180, 0, 1});
	Check((renderer.RenderOriginal()[mid] & 255) > 240, "Camera changed without updating depth order");
	ExpectError([&] { renderer.Render({}); }, "Missing DC colors accepted");
	ExpectError([&] { renderer.SetCamera({0, 90, 1}); }, "Vertical camera accepted");
	scene.splats[0].rotation = glm::angleAxis(glm::half_pi<float>(), Vector3f(1, 0, 0));
	GaussianRenderer rotated(scene, 65, 1);
	rotated.SetCamera({0, 0, 1});
	mask = rotated.Coverage();
	Check(mask[mid + 8] < mask[mid + 8 * 65], "Rotation did not change projected covariance");
}
} // namespace

int main(int argc, char** argv)
try
{
	Check(argc == 2, "Pass a test output directory");
	fs::create_directories(argv[1]);
	CheckCamera();
	CheckPLY(argv[1]);
	CheckRenderer();
	CheckDenseTiles();
	return 0;
}
catch (const std::exception& e)
{
	std::cerr << e.what() << '\n';
	return 1;
}

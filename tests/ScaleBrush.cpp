#include "GaussianBrush.h"
#include "TestChecks.h"
#include <chrono>

namespace
{
using Clock = std::chrono::steady_clock;
double Milliseconds(Clock::time_point start)
{
	return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
}

// Keep the edited plane larger in the center of an 11 x 11 arrangement.
// All copies are real, separately indexed 3D Gaussians in the frustum.
// No instancing, invisible padding, new assets, or changes to the editor.
GaussianScene Arrange(const GaussianScene& model, std::vector<double>& weights, size_t count)
{
	const double a = glm::radians(PLANE_CAMERA.yaw), b = glm::radians(PLANE_CAMERA.pitch);
	const Vector3d x(std::cos(a) * std::cos(b), std::sin(b), std::sin(a) * std::cos(b));
	const Vector3d z(-std::sin(a), 0, std::cos(a));
	const auto rotation = glm::quat_cast(glm::transpose(Matrix3x3d(x, glm::cross(z, x), z)));
	const auto center = model.GetBounds().center;
	double radius = 0;
	for (const auto& g : model.splats) radius = std::max(radius, glm::length(Vector3d(g.center) - center));
	const auto confidence = weights;
	weights.clear();
	weights.reserve(count);
	GaussianScene scene;
	scene.splats.reserve(count);
	const auto place = [&](int y, int zIndex, double extent) {
		const Vector3d origin(0, 0.25 * y, 0.25 * zIndex);
		for (size_t i = 0; i < model.splats.size() && scene.splats.size() < count; ++i)
		{
			auto g = model.splats[i];
			g.center = Vector3f(origin + rotation * (Vector3d(g.center) - center) * (extent / radius));
			g.rotation = glm::quat(rotation * glm::dquat(g.rotation));
			g.scale *= float(extent / radius);
			scene.splats.push_back(g);
			weights.push_back(confidence.at(i));
		}
	};
	place(0, 0, 0.35);
	for (int y = -5; y <= 5; ++y)
		for (int j = -5; j <= 5; ++j)
			if (std::abs(y) > 1 || std::abs(j) > 1) place(y, j, 0.115);
	return scene;
}
} // namespace

int main(int argc, char** argv)
try
{
	Check(argc == 3, "Pass the model directory and splat count.");
	const auto count = std::stoull(argv[2]);
	Check(count >= 100000 && count <= 10000000, "Use 100000 to 10000000 splats.");
	std::vector<double> weights;
	const auto start = Clock::now();
	const auto model = GaussianScene::LoadPLY(std::filesystem::path(argv[1]) / "plane.ply", &weights);
	const auto scene = Arrange(model, weights, size_t(count));
	std::cout << scene.splats.size() << " splats, load and generate " << Milliseconds(start) << " ms\n" << std::flush;
	const auto index = Clock::now();
	GaussianBrush brush(scene, weights, 6);
	std::cout << "Index and colors " << Milliseconds(index) << " ms\n" << std::flush;
	const auto camera = Clock::now();
	brush.SetCamera({0, 0, 1.08});
	std::cout << "Prepare view " << Milliseconds(camera) << " ms, projected " << brush.ProjectedCount()
	          << ", selectable " << brush.Picks().size() << '\n' << std::flush;
	Check(brush.Graph().Active() == count && !brush.Graph().Built() && brush.ProjectedCount() == count,
	      "Unexpected hidden padding or non-lazy graph.");
	const auto& picks = brush.Picks();
	Check(!picks.empty(), "No selectable Gaussians.");
	const auto distance = [&](auto p) {
		if (p.id >= model.splats.size()) return 1000000;
		return (p.x - 256) * (p.x - 256) + (p.y - 256) * (p.y - 256);
	};
	auto p = *std::min_element(picks.begin(), picks.end(), [&](auto u, auto v) { return distance(u) < distance(v); });
	Check(p.id < model.splats.size(), "No visible center plane.");
	std::vector<uint32_t> expected;
	for (int run = 0; run < 2; ++run)
	{
		const auto begin = Clock::now();
		size_t records = 0, paths = 0, deposits = 0, peak = 0;
		for (int j = 0; j < 12; ++j)
		{
			const int x = p.x + j;
			brush.Paint({j ? x - 1 : x, p.y, x, p.y, 4, BrushStroke::PALETTE[0], j == 0}, {128, 1});
			records += brush.Rows().size();
			paths += brush.LastSolve().paths;
			deposits += brush.LastSolve().deposits;
			peak = std::max(peak, brush.LastSolve().bytes);
		}
		const auto ms = Milliseconds(begin);
		std::cout << (run == 0 ? "First touch" : "Warm graph") << " " << ms
		          << " ms, selections " << records << ", paths " << paths << ", deposits " << deposits
		          << ", peak solver bytes " << peak << ", graph rows "
		          << brush.Graph().Built() << '\n';
		if (!run) expected = brush.Edited();
		Check(brush.Changed() && brush.Edited() == expected && brush.Edited() != brush.Original(),
		      "Large-scene edit changed under replay or missed the target.");
		Check(brush.Undo() && brush.Edited() == brush.Original(), "Large-scene undo failed.");
	}
	return 0;
}
catch (const std::exception& e)
{
	std::cerr << e.what() << '\n';
	return 1;
}

#include "GaussianSolver.h"
#include "Scene.h"
#include <stdexcept>

GaussianField GaussianSolver::SolveHeat(const GaussianScene& scene, const PDESolver::HeatOptions& options,
                                        std::optional<Vector3d> source, double radius, bool keepFrames)
{
	const auto bounds = scene.GetBounds();
	const auto target = source.value_or(bounds.center + bounds.radius * Vector3d(0.85, -0.12, -0.10));
	if (!(radius > 0 && std::isfinite(radius)) || !std::isfinite(glm::dot(target, target)))
		throw std::invalid_argument("Invalid Gaussian heat source or radius.");

	const GaussianGraph graph(scene, options.workers);
	// Snap the initial hot spot to the nearest participating splat. A
	// camera change then affects only projection, never the PDE itself.
	double closest = DBL_MAX;
	Vector3d center = target;
	for (const auto& node : graph.GetNodes())
	{
		const Vector3d p(scene.splats[node.splat].center);
		const double d = glm::distance(p, target);
		if (d < closest)
		{
			closest = d;
			center = p;
		}
	}
	std::vector<double> initial;
	initial.reserve(graph.GetNodes().size());
	for (const auto& node : graph.GetNodes())
	{
		const auto delta = (Vector3d(scene.splats[node.splat].center) - center) / bounds.radius;
		const double d = glm::length(delta) / radius;
		initial.push_back(std::exp(-0.5 * d * d));
	}
	auto field = graph.SolveHeat(initial, options, keepFrames);
	field.source = center;
	return field;
}

GaussianField GaussianSolver::SolveVolume(const GaussianScene& scene, const PDESolver::Options& options,
                                          unsigned workers, double variation, const std::filesystem::path& cube)
{
	if (!(variation >= 0 && variation <= 0.7))
		throw std::invalid_argument("Use a coefficient variation from 0 to 0.7.");
	const auto bounds = scene.GetBounds();
	GaussianField field;
	std::vector<Vector3d> points;
	for (size_t i = 0; i < scene.splats.size(); ++i)
		if (scene.splats[i].Active())
		{
			field.active.push_back(uint32_t(i));
			points.push_back((Vector3d(scene.splats[i].center) - bounds.center) / bounds.radius);
		}

	// Keep the splats strictly inside a closed domain even for open meshes.
	constexpr double R = 1.25;
	Scene domain;
	auto* box = domain.CreateSceneObject(Vector3f(0), Vector3f(0), float(R));
	box->CreatePrimitivesFromMesh(cube.string(), true);
	const PDESolver solver(*box);

	// s = sqrt(alpha), H = 1 + (1 + z/R)^2. U = H/5 solves
	// -Delta U + q U = 0 with q = 2/(R^2 H). Recover u = U/s.
	const auto root = [variation](const Vector3d& p) {
		const double y = p.y / R;
		return 1 + variation * (y - 0.25 * y * y);
	};
	const auto H = [](const Vector3d& p) {
		const double z = 1 + p.z / R;
		return 1 + z * z;
	};
	const double majorant = 2 / (R * R);
	const auto coefficients = [=](const Vector3d& p) {
		const double s = root(p), lap = -0.5 * variation / (R * R);
		const double sigma = s * (s * majorant / H(p) - lap);
		return PDESolver::Coefficients{s, lap, sigma, 0};
	};
	const auto exact = [=](const Vector3d& p) { return H(p) / (5 * root(p)); };
	auto result = solver.SolveVariable({coefficients, exact, majorant}, points, options, workers);

	field.paths = result.paths;
	field.reused = result.reused;
	field.probes = result.probes;
	field.volumeEvents = result.volumeEvents;
	field.startsOnly = std::move(result.startsOnly);
	auto& frame = field.frames.emplace_back();
	frame.estimate = std::move(result.values);
	field.low = DBL_MAX;
	field.high = -DBL_MAX;
	for (size_t i = 0; i < points.size(); ++i)
	{
		const double ref = exact(points[i]), value = frame.estimate[i];
		const double error = value - ref;
		frame.reference.push_back(ref);
		frame.rmse += error * error;
		if (!field.startsOnly.empty())
		{
			const double startError = field.startsOnly[i] - ref;
			field.startsRMSE += startError * startError;
		}
		field.low = std::min({field.low, ref, value});
		field.high = std::max({field.high, ref, value});
		field.maxError = std::max(field.maxError, std::abs(error));
	}
	frame.rmse = std::sqrt(frame.rmse / points.size());
	field.startsRMSE = std::sqrt(field.startsRMSE / points.size());
	return field;
}

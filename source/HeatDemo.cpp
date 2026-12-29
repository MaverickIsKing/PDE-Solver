#include "HeatDemo.h"
#include "HeatBall.h"
#include <chrono>

namespace
{
using Clock = std::chrono::steady_clock;

double Seconds(Clock::time_point start) { return std::chrono::duration<double>(Clock::now() - start).count(); }

void Describe(const PDESolver::HeatOptions& options, size_t count, bool integrated)
{
	const bool probes = options.sampling.method == PDESolver::WALK_ON_PROBES;
	const char* name = integrated ? "ST-WoP" : probes ? "WoP" : "WoS";
	std::cout << "CPU 3D heat " << name << " | " << count << " queries | " << options.frames
	          << " frames | t = 0 to " << options.duration << " | " << options.sampling.walks
	          << (probes ? " walks per probe | seed " : " walks per query | seed ") << options.sampling.seed
	          << " | CPU threads " << options.workers << std::endl;
}
} // namespace

HeatDemo::HeatDemo(const PDESolver& solver, const PDESlice& slice) : mSolver(solver), mSlice(slice)
{
	const auto bounds = solver.GetBVH().GetBounds();
	const Vector3d extent = Vector3d(bounds.max) - Vector3d(bounds.min);
	mLength = 0.5 * std::max({extent.x, extent.y, extent.z});
	mCenterZ = bounds.min.z + 0.5 * extent.z;
}

void HeatDemo::Sample(const PDESolver::HeatProblem& problem, const PDESolver::HeatOptions& options)
{
	Describe(options, mSlice.points.size(), false);
	const auto start = Clock::now();
	auto result = mSolver.SolveHeat(problem, mSlice, options);
	std::cout << "Solve time " << Seconds(start) << " s | " << result.frames.back().paths
	          << " paths shared across frames | " << result.steps << " sphere samples\n";
	mFields = std::move(result.frames);
}

std::vector<PDEImage> HeatDemo::Images(double duration, const Reference& exact) const
{
	const auto& last = mFields.back();
	if (last.probes)
		std::cout << last.probes << " probes | " << last.reused << " reused exits\n";
	std::vector<PDEImage> frames;
	frames.reserve(mFields.size());
	for (size_t i = 0; i < mFields.size(); ++i)
	{
		const double t = duration * (double(i) / (mFields.size() - 1));
		std::function<double(const Vector3d&)> reference;
		if (exact)
			reference = [&](const Vector3d& p) { return exact(p, t); };
		frames.emplace_back(mSlice, mFields[i], reference, t);
	}
	PDEImage::ShareScales(frames);
	return frames;
}

std::vector<PDEImage> HeatDemo::Gaussian(PDESolver::HeatOptions options)
{
	// Start at the slice point furthest from the surface, even on a
	// concave mesh whose bounding-box center may lie outside.
	Vector3d center = mSlice.points.front(), nearest;
	double best = -1;
	for (const auto& p : mSlice.points)
	{
		const double distance = mSolver.GetBVH().ClosestPoint(p, nearest);
		if (distance > best)
		{
			center = p;
			best = distance;
		}
	}
	options.diffusivity *= mLength * mLength;
	const double variance = 0.15 * 0.15 * mLength * mLength;
	const auto exact = [center, variance, alpha = options.diffusivity](const Vector3d& p, double t) {
		const double spread = variance + 2 * alpha * t;
		const double ratio = variance / spread;
		return ratio * std::sqrt(ratio) * std::exp(-glm::dot(p - center, p - center) / (2 * spread));
	};
	Sample({[&](const Vector3d& p) { return exact(p, 0); }, exact}, options);
	return Images(options.duration, exact);
}

std::vector<PDEImage> HeatDemo::Pulse(PDESolver::HeatOptions options, const HeatPulse::Schedule& pulse,
                                      PulseOptions mode)
{
	options.diffusivity *= mLength * mLength;
	std::vector<double> rate, derivative;
	if (mode.integrated)
	{
		const auto problem = pulse.Integrated(mCenterZ, mLength);
		Describe(options, mSlice.points.size(), true);
		const auto start = Clock::now();
		const auto& s = options.sampling;
		if (!mCache || s.walks != mSettings.walks || s.epsilon != mSettings.epsilon ||
		    s.seed != mSettings.seed || options.workers != mSettings.workers)
		{
			const SpaceTimeHeat::Settings settings{s.walks, s.epsilon, s.seed, options.workers};
			mCache = std::make_unique<SpaceTimeHeat>(mSolver, mSlice.points, settings);
			mSettings = settings;
			const auto& stats = mCache->GetStats();
			std::cout << "Cache built in " << Seconds(start) << " s | " << stats.paths
			          << " paths shared across frames | " << stats.steps << " steps | " << stats.bytes
			          << " cache bytes | " << HeatBall::Law::TableBytes() << " shared table bytes\n";
		}
		else
			std::cout << "Replaying cached exits without new walks.\n";
		const auto replay = Clock::now();
		std::vector<double> times(options.frames);
		for (int i = 0; i < options.frames; ++i)
			times[i] = options.duration * (double(i) / (options.frames - 1));
		auto response = mCache->Evaluate(problem, times, options.diffusivity, mode.saveSensitivities);
		mFields = std::move(response.frames);
		if (mode.saveSensitivities)
		{
			rate = std::move(response.rate.back());
			derivative = std::move(response.diffusivityDerivative.back());
			// Convert the world-space derivative back to the CLI control.
			for (auto& value : derivative)
				value *= mLength * mLength;
		}
		std::cout << "Evaluation " << Seconds(replay) << " s | total " << Seconds(start) << " s\n";
	}
	else
		Sample(pulse.Sampled(mCenterZ, mLength), options);

	Reference exact;
	if (mode.cube)
		exact = [&](const Vector3d& p, double t) { return pulse.Cube(p, t, options.diffusivity); };
	else
		std::cout << "Estimate only. The analytic pulse reference is available on the bundled cube.\n";
	auto frames = Images(options.duration, exact);
	if (!rate.empty())
	{
		frames.back().SetSensitivities(std::move(rate), std::move(derivative));
		std::cout << "CSV sensitivities give temperature change per unit time (du_dt) and per unit of "
		             "normalized diffusivity (du_dkappa).\n";
	}
	return frames;
}

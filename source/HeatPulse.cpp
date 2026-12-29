#include "HeatPulse.h"
#include <stdexcept>

namespace HeatPulse
{
namespace
{
struct Interval
{
	double mass, moment;
};

// The killed heat semigroup on [-1,1] applied to 1 and x. Use reflected
// images for short times, then the even and odd Dirichlet eigenfunctions.
Interval Surviving(double x, double t)
{
	if (t < 0.05)
	{
		const double width = 2 * std::sqrt(t);
		auto right = [width](double p) {
			return std::erfc((1 - p) / width) - std::erfc((3 + p) / width);
		};
		const double plus = right(x), minus = right(-x);
		return {1 - plus - minus, x - plus + minus};
	}
	Interval value{};
	for (int j = 1; j <= 12; ++j)
	{
		const double k = j * glm::pi<double>();
		const double odd = (j - 0.5) * glm::pi<double>();
		const double sign = j % 2 ? 2 : -2;
		value.mass += sign * std::cos(odd * x) * std::exp(-odd * odd * t) / odd;
		value.moment += sign * std::sin(k * x) * std::exp(-k * k * t) / k;
	}
	return value;
}

// Subtract the surviving initial heat from the harmonic extension. This
// separation-of-variables reference has no walk or probe parameters.
double CubeStep(const Vector3d& p, double t, Profile profile)
{
	if (t <= 0)
		return 0;
	const auto z = Surviving(p.z, t);
	const double xy = Surviving(p.x, t).mass * Surviving(p.y, t).mass;
	if (profile == Profile::Uniform)
		return 1 - xy * z.mass;
	return 0.5 * (1 + p.z - xy * (z.mass + z.moment));
}

auto Amplitude(const Schedule& schedule, double centerZ, double length)
{
	if (!std::isfinite(schedule.on) || schedule.on < 0 || !std::isfinite(schedule.off) ||
	    (schedule.off != 0 && schedule.off <= schedule.on))
		throw std::invalid_argument("Expected a nonnegative onset and a later shutoff time (0 leaves the heat on).");
	if (!std::isfinite(centerZ) || !std::isfinite(length) || length <= 0)
		throw std::invalid_argument("Invalid mesh scale for boundary heating.");
	return [profile = schedule.profile, centerZ, length](const Vector3d& p) {
		return profile == Profile::Uniform ? 1.0 : 0.5 * (1 + (p.z - centerZ) / length);
	};
}
} // namespace

SpaceTimeHeat::Problem Schedule::Integrated(double centerZ, double length) const
{
	const auto amplitude = Amplitude(*this, centerZ, length);
	SpaceTimeHeat::Problem problem{0, {{on, amplitude}}};
	if (off > 0)
		problem.jumps.push_back({off, [amplitude](const Vector3d& p) { return -amplitude(p); }});
	return problem;
}

PDESolver::HeatProblem Schedule::Sampled(double centerZ, double length) const
{
	const auto amplitude = Amplitude(*this, centerZ, length);
	return {PDESolver::HeatProblem::Uniform{0},
	        [amplitude, start = on, stop = off](const Vector3d& p, double t) {
		        return t >= start && (stop == 0 || t < stop) ? amplitude(p) : 0.;
	        }};
}

double Schedule::Cube(const Vector3d& p, double t, double diffusivity) const
{
	const double rise = CubeStep(p, diffusivity * (t - on), profile);
	return off == 0 ? rise : rise - CubeStep(p, diffusivity * (t - off), profile);
}
} // namespace HeatPulse

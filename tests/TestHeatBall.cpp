#include "HeatBall.h"
#include "HeatRadius.h"
#include "PDEKernel.h"
#include <limits>
#include <stdexcept>

namespace
{
void Check(bool condition, const char* message)
{
	if (!condition)
		throw std::runtime_error(message);
}

// Marginal CDF at an arbitrary radius, found by reducing the heat equation
// to the 1D sine series for r times the radial survival probability.
double Marginal(double r, double t)
{
	double sum = 0;
	for (int i = 1; i <= 80; ++i)
	{
		const double k = i * glm::pi<double>();
		const double sinc = r == 0 ? 1 : std::sin(k * r) / (k * r);
		sum += (i % 2 ? 2 : -2) * sinc * std::exp(-k * k * t);
	}
	return 1 - sum;
}

void TestMarginal()
{
	double worst = 0;
	for (double r : {0., 0.1, 0.27, 0.493, 0.5999, 0.6})
		for (double t : {0.003, 0.009, 0.023, 0.05, 0.11, 0.25, 0.5, 1., 3.})
		{
			// Integrate against the *unconditional* Poisson exit density.
			constexpr int n = 4096;
			double mass = 0;
			for (int i = 0; i < n; ++i)
			{
				const double cosine = (2.0 * i + 1) / n - 1;
				const double d = std::sqrt(1 + r * r - 2 * r * cosine);
				const double weight = (1 - r * r) / (d * d * d);
				mass += weight * HeatBall::Law(r, cosine).Evaluate(t).cdf;
			}
			worst = std::max(worst, std::abs(mass / n - Marginal(r, t)));
		}
	std::cout << "Maximum marginal CDF error " << worst << '\n';
	Check(worst < 0.00015, "Angular marginal");
}

// The conditional Laplace transform is the screened-to-ordinary ratio
// from the steady solver, an independent modified-Bessel computation.
void TestTransform()
{
	double worst = 0;
	for (double r : {0., 0.25, 0.491, 0.599, 0.6})
		for (double mu : {-1., -0.23, 0.8, 0.99, 1.})
		{
			const HeatBall::Law law(r, mu);
			const Vector3d a(r, 0, 0), n(mu, std::sqrt(1 - mu * mu), 0);
			const double d = glm::length(n - a);
			for (double lambda : {0.1, 1., 4.})
			{
				const double exact = std::exp(PDEKernel::LogExitWeight(lambda, a, n, d * d * d / (1 - r * r)));
				double transform = 0, previous = 0;
				constexpr int count = 16384;
				for (int i = 1; i <= count; ++i)
				{
					const double t = i * (4.0 / count);
					const auto value = law.Evaluate(t);
					Check(value.cdf >= previous - 1e-14 && value.cdf <= 1 && value.density >= 0,
					      "CDF bounds or monotonicity");
					transform += (value.cdf - previous) * std::exp(-lambda * (t - 2.0 / count));
					previous = value.cdf;
				}
				worst = std::max(worst, std::abs(exact - transform));
			}
		}
	std::cout << "Maximum Laplace transform error " << worst << '\n';
	Check(worst < 0.0001, "Screened Poisson transform");
}

void TestInterpolation()
{
	double worst = 0, slope = 0;
	std::mt19937_64 generator(123);
	auto uniform = [&]() { return (generator() >> 11) * 0x1.0p-53; };
	for (int i = 0; i < 600; ++i)
	{
		const double r = i % 7 == 0 ? 0.6 : 0.6 * uniform();
		const double mu = i % 3 == 0 ? 1 - 0.08 * uniform() : 2 * uniform() - 1;
		const double t = 0.001 * std::pow(4000., uniform());
		const HeatBall::Law law(r, mu);
		const auto direct = HeatBall::Spectral(r, mu, t), value = law.Evaluate(t);
		worst = std::max(worst, std::abs(direct.cdf - value.cdf));
		slope = std::max(slope, std::abs(direct.density - value.density));
		const double h = 1e-7;
		const double fd = (law.Evaluate(t + h).cdf - law.Evaluate(t - h).cdf) / (2 * h);
		Check(std::abs(fd - value.density) < 1e-5, "Inconsistent density");
		const double p = uniform();
		Check(std::abs(law.Evaluate(law.Quantile(p)).cdf - p) < 1e-9, "Inconsistent inverse CDF");
	}
	std::cout << "Maximum sampled CDF error " << worst << " | density error " << slope << '\n';
	Check(worst < 0.0003 && slope < 0.05, "Kernel interpolation");
}

void TestClockTails()
{
	for (double r : {0., 0.41, 0.6})
		for (double mu : {-1., 0.21, 0.99999, 1.})
		{
			const HeatBall::Law law(r, mu);
			double previous = 0;
			for (double p : {0., 1e-15, 1e-10, 1e-6, 1. / 256, 1. / 32, 0.125, 0.75,
			                 0.999, 1. - 1e-10, std::nextafter(1., 0.), 1.})
			{
				const double t = law.Quantile(p);
				Check(t >= previous && t <= HeatBall::Law::Saturation, "Inverted clock is not monotone");
				Check(std::abs(law.Evaluate(t).cdf - p) < 1e-12, "Clock inversion in a tail");
				previous = t;
			}
		}
}

// Direct integration of the absorbing radial law. At very short times
// use the free Maxwell CDF, whose missing exit mass is below 1e-25.
double RadiusCDF(double r, double t)
{
	const double pi = glm::pi<double>();
	if (t <= 1.0 / 256)
	{
		const double x = r / (2 * std::sqrt(t));
		return std::erf(x) - 2 * x * std::exp(-x * x) / std::sqrt(pi);
	}
	double mass = 0, value = 0;
	for (int i = 1; i <= 48; ++i)
	{
		const double k = i * pi;
		const double weight = std::exp(-(i * i - 1) * pi * pi * t);
		mass += i % 2 ? weight : -weight;
		value += weight * (std::sin(k * r) / k - r * std::cos(k * r));
	}
	return value / mass;
}

void TestSurvivingRadius()
{
	double worst = 0, second = 0;
	constexpr int count = 4096;
	for (double t : {1e-15, 0.003, 0.0042, 0.0183, 0.0451, 0.071, 0.0982, 0.12, 0.201, 0.47, 1.1, 8.})
	{
		Check(HeatBall::SurvivorRadius(0).At(t) == 0 && HeatBall::SurvivorRadius(1).At(t) == 1,
		      "Surviving radius endpoints");
		double previous = 0, moment = 0;
		for (int j = 0; j < count; ++j)
		{
			const double p = (j + 0.5) / count;
			const HeatBall::SurvivorRadius sample(p);
			const double r = sample.At(t);
			Check(r >= previous && r < 1 && sample.At(0) == 0, "Invalid surviving radius");
			worst = std::max(worst, std::abs(RadiusCDF(r, t) - p));
			moment += r * r;
			previous = r;
		}
		double exact = 6 * t;
		if (t > 1.0 / 256)
		{
			double mass = 0, value = 0;
			for (int n = 1; n <= 48; ++n)
			{
				const double k = glm::pi<double>() * n;
				const double weight = (n % 2 ? 1 : -1) * std::exp(-(n * n - 1) * glm::pi<double>() * glm::pi<double>() * t);
				mass += weight;
				value += weight * (1 - 6 / (k * k));
			}
			exact = value / mass;
		}
		second = std::max(second, std::abs(moment / count - exact));
	}
	std::cout << "Surviving radius max CDF error " << worst << " | second moment error " << second << '\n';
	Check(worst < 0.0002 && second < 0.0001, "Surviving heat radius interpolation");
}

void TestInputs()
{
	const HeatBall::Law law(0, 1);
	Check(law.Evaluate(-1).cdf == 0 && law.Evaluate(0).density == 0 &&
	      law.Evaluate(std::numeric_limits<double>::infinity()).cdf == 1, "Bad time endpoints");
	auto invalid = [](auto f) {
		try { f(); }
		catch (const std::invalid_argument&) { return true; }
		return false;
	};
	const double nan = std::numeric_limits<double>::quiet_NaN();
	Check(invalid([] { HeatBall::Law(0.61, 0); }) && invalid([] { HeatBall::Law(0, -1.01); }) &&
	      invalid([&] { law.Quantile(nan); }) && invalid([&] { law.Evaluate(nan); }), "Invalid kernel input");
	Check(invalid([] { HeatBall::SurvivorRadius(-0.1); }) &&
	      invalid([&] { HeatBall::SurvivorRadius(0.2).At(nan); }), "Invalid radius input");
}
} // namespace

int main()
try
{
	TestInputs();
	TestMarginal();
	TestTransform();
	TestInterpolation();
	TestClockTails();
	TestSurvivingRadius();
}
catch (const std::exception& error)
{
	std::cerr << error.what() << '\n';
	return 1;
}

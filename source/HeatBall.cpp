#include "HeatBall.h"
#include "PDEProbes.h"
#include <array>
#include <cmath>
#include <stdexcept>

namespace HeatBall
{
namespace
{
constexpr int DEGREE = 56;
constexpr double FIRST = 0.001, LAST = 4, CUTOFF = 48;
constexpr int RADII = 48, ANGLES = 80, RATE = 96, TIMES = RATE * 3 / 2;
constexpr double RMAX = PDEProbes::MAX_OFFSET;
struct Coefficients
{
	std::array<Value, DEGREE + 1> terms{};
	int count = 0;
};

void Validate(double r, double cosine)
{
	if (!(r >= 0 && r <= RMAX && cosine >= -1 && cosine <= 1))
		throw std::invalid_argument("Invalid probe radius or angle.");
}

// Upward recurrence gives j_l and j_(l-1) in the oscillatory region.
struct Pair { double current, previous; };

Pair Oscillatory(int l, double x)
{
	const double inv = 1 / x;
	double a = std::sin(x) * inv, b = (a - std::cos(x)) * inv;
	for (int i = 1; i < l; ++i)
	{
		const double next = (2 * i + 1) * inv * b - a;
		a = b;
		b = next;
	}
	return {b, a};
}

// Spherical Bessel j_l. Below the turning point normalize Miller's
// downward recurrence by whichever of j_0, j_1 is larger.
double Bessel(int l, double x)
{
	if (x == 0)
		return l == 0 ? 1 : 0;
	if (l == 0)
		return std::sin(x) / x;
	if (x >= l)
		return Oscillatory(l, x).current;
	if (x < 0.01)
	{
		double power = 1;
		for (int i = 1; i <= l; ++i)
			power *= x / (2 * i + 1);
		const double first = x * x / (2 * (2 * l + 3));
		return power * (1 - first + first * x * x / (4 * (2 * l + 5)));
	}
	const double inv = 1 / x, j0 = std::sin(x) * inv, j1 = (j0 - std::cos(x)) * inv;
	double a = 0, b = 1, target = 0;
	for (int i = l + 36; i > 0; --i)
	{
		if (i == l)
			target = b;
		const double next = (2 * i + 1) * inv * b - a;
		a = b;
		b = next;
		if (std::abs(b) > 1e100)
		{
			a *= 1e-100;
			b *= 1e-100;
			target *= 1e-100;
		}
	}
	return target * (std::abs(j0) > std::abs(j1) ? j0 / b : j1 / a);
}

struct Mode
{
	double root, lambda, scale;
};

// Safeguard Newton with interlacing brackets, including the first root
// of high degrees where the previous pair is far from symmetric.
double Root(int l, bool positiveLeft, double lo, double hi)
{
	double x = 0.5 * (lo + hi);
	for (int iter = 0; iter < 64; ++iter)
	{
		const Pair f = Oscillatory(l, x);
		if ((f.current > 0) == positiveLeft)
			lo = x;
		else
			hi = x;
		const double derivative = f.previous - (l + 1) * f.current / x;
		const double next = derivative == 0 ? lo : x - f.current / derivative;
		if (derivative != 0 && std::abs(next - x) < 1e-15 * x)
			return x;
		x = next > lo && next < hi ? next : 0.5 * (lo + hi);
		if (x == lo || x == hi)
			return x;
	}
	throw std::runtime_error("Could not bracket a heat ball eigenvalue.");
}

// Positive roots interlace with the previous degree, starting with k*pi.
// Bracket first so no platform-specific special functions are needed.
struct Spectrum
{
	std::array<std::vector<Mode>, DEGREE + 1> modes;

	Spectrum()
	{
		std::vector<double> zeros;
		const double pi = glm::pi<double>();
		const int count = int(std::ceil(std::sqrt(CUTOFF / FIRST) / pi)) + DEGREE;
		for (int i = 1; i <= count; ++i)
			zeros.push_back(i * pi);
		for (int l = 0; l <= DEGREE; ++l)
		{
			if (l)
			{
				for (size_t i = 0; i + 1 < zeros.size(); ++i)
					zeros[i] = Root(l, i % 2 == 0, zeros[i], zeros[i + 1]);
				zeros.pop_back();
			}
			for (double x : zeros)
				if (x * x * FIRST <= CUTOFF)
					modes[l].push_back({x, x * x, 2 / (x * Bessel(l + 1, x))});
		}
	}
};

// For boundary data P_l, expand its harmonic extension r^l in the
// Dirichlet eigenbasis. Evolve that expansion to get the unexited part.
// The time derivative of the exited part gains a positive lambda factor.
struct Radial
{
	std::array<std::vector<Mode>, DEGREE + 1> modes;

	explicit Radial(double r)
	{
		static const Spectrum spectrum;
		for (int l = 0; l <= (r == 0 ? 0 : DEGREE); ++l)
			for (const Mode& m : spectrum.modes[l])
				modes[l].push_back({m.root, m.lambda, m.scale * Bessel(l, m.root * r)});
	}

	Coefficients At(double t) const
	{
		Coefficients c{};
		for (int l = 0; l <= DEGREE; ++l)
		{
			if (modes[l].empty() || modes[l].front().lambda * t > CUTOFF)
				break;
			++c.count;
			for (const Mode& m : modes[l])
			{
				if (m.lambda * t > CUTOFF)
					break;
				const double term = m.scale * std::exp(-m.lambda * t);
				c.terms[l].cdf += term;
				c.terms[l].density += m.lambda * term;
			}
		}
		return c;
	}
};

struct Angular
{
	std::array<double, DEGREE + 1> weights;

	Angular(double r, double cosine)
	{
		const double d = std::sqrt(1 + r * r - 2 * r * cosine);
		const double invPoisson = d * d * d / (1 - r * r);
		double previous = 0, current = 1;
		for (int l = 0; l <= DEGREE; ++l)
		{
			weights[l] = invPoisson * (2 * l + 1) * current;
			const double next = ((2 * l + 1) * cosine * current - l * previous) / (l + 1);
			previous = current;
			current = next;
		}
	}

	Value Sum(const Coefficients& c) const
	{
		double tail = 0, density = 0;
		for (int l = 0; l < c.count; ++l)
		{
			tail += weights[l] * c.terms[l].cdf;
			density += weights[l] * c.terms[l].density;
		}
		return {std::clamp(1 - tail, 0.0, 1.0), std::max(0.0, density)};
	}
};

constexpr double Time(int i) { return double(i * i) / (RATE * RATE); }
static_assert(Time(TIMES) == Law::Saturation);

struct Interval { double start, width, inverse; };
constexpr auto Intervals()
{
	std::array<Interval, TIMES> bins{};
	for (int i = 0; i < TIMES; ++i)
	{
		const double width = Time(i + 1) - Time(i);
		bins[i] = {Time(i), width, 1 / width};
	}
	return bins;
}
constexpr auto bins = Intervals();
} // namespace

Value Spectral(double r, double cosine, double t)
{
	Validate(r, cosine);
	if (std::isnan(t))
		throw std::invalid_argument("Invalid probe time.");
	if (t <= FIRST)
		return {0, 0};
	if (t >= LAST)
		return {1, 0};
	return Angular(r, cosine).Sum(Radial(r).At(t));
}

struct Law::Table
{
	Knot data[RADII + 1][ANGLES + 1][TIMES + 1];

	Table()
	{
		for (int i = 0; i <= RADII; ++i)
		{
			const double u = double(i) / RADII;
			const double r = RMAX * u * (3 - u) * 0.5;
			const Radial radial(r);
			std::array<Coefficients, TIMES + 1> coefficients{};
			for (int k = 1; k < TIMES; ++k)
				if (Time(k) > FIRST)
					coefficients[k] = radial.At(Time(k));
			for (int j = 0; j <= ANGLES; ++j)
			{
				// v = (distance - (1-r))/(2r). Concentrate samples near
				// the closest exit and near the maximum start radius.
				const double w = double(j) / ANGLES, v = w * (1 + w) * 0.5;
				const Angular angular(r, 1 - 2 * v * (1 - r + r * v));
				auto& row = data[i][j];
				row[0] = {0, 0};
				for (int k = 1; k <= TIMES; ++k)
				{
					Value value = Time(k) <= FIRST ? Value{0, 0} :
					              k == TIMES ? Value{1, 0} : angular.Sum(coefficients[k]);
					row[k] = {std::max(row[k - 1].cdf, float(value.cdf)), float(value.density)};
					// Each end slope in [0, 3*secant] makes the cubic
					// monotone, including intervals rounded to a plateau.
					const float limit = float(3 * (row[k].cdf - row[k - 1].cdf) / (Time(k) - Time(k - 1)));
					row[k - 1].density = std::min(row[k - 1].density, limit);
					row[k].density = std::min(row[k].density, limit);
				}
			}
		}
	}
};

std::size_t Law::TableBytes() { return sizeof(Table); }

Law::Law(double r, double cosine)
{
	Validate(r, cosine);
	static const Table table;
	const double d = std::sqrt(1 + r * r - 2 * r * cosine);
	const double v = (1 - cosine) / (d + 1 - r);
	const double x = RADII * 0.5 * (3 - std::sqrt(9 - 8 * r / RMAX));
	const double y = ANGLES * 0.5 * (std::sqrt(1 + 8 * v) - 1);
	const int i = std::min(int(x), RADII - 1), j = std::min(int(y), ANGLES - 1);
	const double a = std::clamp(x - i, 0.0, 1.0), b = std::clamp(y - j, 0.0, 1.0);
	rows[0] = table.data[i][j];
	rows[1] = table.data[i][j + 1];
	rows[2] = table.data[i + 1][j];
	rows[3] = table.data[i + 1][j + 1];
	weights[0] = (1 - a) * (1 - b);
	weights[1] = (1 - a) * b;
	weights[2] = a * (1 - b);
	weights[3] = a * b;
}

Value Law::At(int i) const
{
	if (weights[0] == 1)
		return {rows[0][i].cdf, rows[0][i].density};
	Value value{};
	for (int j = 0; j < 4; ++j)
	{
		value.cdf += weights[j] * rows[j][i].cdf;
		value.density += weights[j] * rows[j][i].density;
	}
	return value;
}

Value Law::Evaluate(double t) const
{
	if (t <= FIRST)
		return {0, 0};
	if (t >= Saturation)
		return {1, 0};
	if (std::isnan(t))
		throw std::invalid_argument("Invalid probe time.");
	const int i = std::min(int(RATE * std::sqrt(t)), TIMES - 1);
	const auto& interval = bins[i];
	const double width = interval.width;
	const double u = (t - interval.start) * interval.inverse;
	const Value left = At(i), right = At(i + 1);
	const double delta = right.cdf - left.cdf;
	const double a = width * left.density;
	const double b = 3 * delta - 2 * a - width * right.density;
	const double c = a + width * right.density - 2 * delta;
	return {std::clamp(left.cdf + u * (a + u * (b + u * c)), 0.0, 1.0),
	        std::max(0.0, (a + u * (2 * b + 3 * u * c)) * interval.inverse)};
}

double Law::Quantile(double probability) const
{
	if (!(probability >= 0 && probability <= 1))
		throw std::invalid_argument("Invalid probe exit probability.");
	if (probability == 0 || probability == 1)
		return probability * Saturation;
	int lo = 0, hi = TIMES;
	while (hi - lo > 1)
	{
		const int mid = (hi + lo) / 2;
		if (At(mid).cdf < probability)
			lo = mid;
		else
			hi = mid;
	}
	// Reuse the two endpoint values while inverting the same monotone
	// Hermite segment as Evaluate. Safeguard Newton near a flat tail.
	const Value left = At(lo), right = At(hi);
	const auto& bin = bins[lo];
	const double delta = right.cdf - left.cdf;
	if (delta <= 0)
		return Time(hi);
	const double a = bin.width * left.density;
	const double b = 3 * delta - 2 * a - bin.width * right.density;
	const double c = a + bin.width * right.density - 2 * delta;
	double lower = 0, upper = 1;
	double u = std::clamp((probability - left.cdf) / delta, 0.0, 1.0);
	for (int i = 0; i < 40; ++i)
	{
		const double error = left.cdf - probability + u * (a + u * (b + u * c));
		if (std::abs(error) < 1e-14 * delta)
			break;
		if (error < 0)
			lower = u;
		else
			upper = u;
		const double slope = a + u * (2 * b + 3 * u * c);
		const double next = slope > 0 ? u - error / slope : lower;
		u = next > lower && next < upper ? next : 0.5 * (lower + upper);
	}
	return bin.start + u * bin.width;
}
} // namespace HeatBall

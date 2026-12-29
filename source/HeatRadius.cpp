#include "HeatRadius.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace HeatBall
{
namespace
{
constexpr int START = 16, RATE = 256, PROB = 512, SPACE = 2048, MODES = 32;
constexpr double PI = 3.14159265358979323846;
using Basis = std::array<double, MODES>;

// Conditional on survival, integrate the radial sine series from 0 to r.
// Factor out exp(-pi^2 t) so that late times retain a well-scaled CDF.
struct Table
{
	float values[(RATE - START + 1) * (PROB + 1)];

	Table()
	{
		std::vector<Basis> basis(SPACE + 1);
		for (int j = 0; j <= SPACE; ++j)
		{
			const double r = double(j) / SPACE;
			for (int k = 1; k <= MODES; ++k)
			{
				const double w = k * PI;
				basis[j][k - 1] = std::sin(w * r) / w - r * std::cos(w * r);
			}
		}
		for (int i = START; i <= RATE; ++i)
		{
			const double t = double(i * i) / (RATE * RATE);
			Basis factors{};
			double mass = 0;
			int count = 0;
			for (int k = 1; k <= MODES; ++k)
			{
				const double weight = std::exp(-(k * k - 1) * PI * PI * t);
				if (weight < 1e-16)
					break;
				mass += k % 2 ? weight : -weight;
				factors[count++] = weight;
			}

			// Invert the increasing radial CDF in a single pass, with
			// denser probability knots near zero and one.
			float* row = values + (i - START) * (PROB + 1);
			row[0] = 0;
			row[PROB] = 1;
			double left = 0, right = 0;
			int j = 0;
			for (int p = 1; p < PROB; ++p)
			{
				const double s = 2.0 * std::min(p, PROB - p) / PROB;
				const double tail = 0.5 * s * s * s;
				const double target = (p <= PROB / 2 ? tail : 1 - tail) * mass;
				while (right < target && j < SPACE)
				{
					++j;
					left = right;
					right = 0;
					for (int k = 0; k < count; ++k)
						right += factors[k] * basis[j][k];
				}
				if (!(right >= target && right > left))
					throw std::runtime_error("Failed to invert the surviving heat radius.");
				row[p] = float((j - 1 + (target - left) / (right - left)) / SPACE);
			}
		}
	}
};
} // namespace

std::size_t SurvivorRadius::TableBytes() { return sizeof(Table); }

SurvivorRadius::SurvivorRadius(double p)
{
	if (!(p >= 0 && p <= 1))
		throw std::invalid_argument("Invalid heat radius quantile.");
	static const Table table;
	const double t = 0.5 * std::cbrt(2 * std::min(p, 1 - p));
	const double x = PROB * (p <= 0.5 ? t : 1 - t);
	const int j = std::min(int(x), PROB - 1);
	column = table.values + j;
	blend = x - j;
}

double SurvivorRadius::At(double t) const
{
	if (!(t >= 0))
		throw std::invalid_argument("Invalid heat radius time.");
	// Below 1/256 the chance of exiting is below 1e-25, so scale
	// the earliest row as a free Gaussian. After t=1 the remaining
	// higher modes are smaller than 2e-13 relative to the first.
	const double x = RATE * std::sqrt(std::min(t, 1.0));
	const int i = std::clamp(int(x), START, RATE - 1);
	const float* left = column + (i - START) * (PROB + 1);
	const float* right = left + (PROB + 1);
	const double a = left[0] + blend * (left[1] - left[0]);
	if (x < START)
	{
		// The upper endpoint of the true support stays at the wall,
		// even when the scaled Gaussian puts negligible mass there.
		return blend == 1 && t > 0 ? 1 : a * (x / START);
	}
	const double b = right[0] + blend * (right[1] - right[0]);
	return a + (x - i) * (b - a);
}
} // namespace HeatBall

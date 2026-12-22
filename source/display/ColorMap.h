#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>

// A field and its legend use exactly the same map, including a constant
// solution, a zero-error field and the square-root scale for splats.
struct ColorMap
{
	double low = 0, high = 1;
	bool error = false, squareRoot = false;

	uint32_t ColorAt(double value) const
	{
		double t = high > low ? std::clamp((value - low) / (high - low), 0.0, 1.0) : (error ? 0 : 0.5);
		if (squareRoot) t = std::sqrt(t);
		auto channel = [t](double a, double b, double c) {
			const double s = t < 0.5 ? 2 * t : 2 * t - 1;
			return uint32_t(std::lround(t < 0.5 ? a * (1 - s) + b * s : b * (1 - s) + c * s));
		};
		const auto r = error ? channel(30, 199, 255) : channel(39, 21, 252);
		const auto g = error ? channel(32, 67, 209) : channel(63, 164, 229);
		const auto b = error ? channel(57, 88, 106) : channel(133, 152, 112);
		return 0xff000000u | (r << 16) | (g << 8) | b;
	}
};

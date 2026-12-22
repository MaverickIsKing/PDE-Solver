#pragma once
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <vector>
#include <stdexcept>

namespace Study
{
inline double Median(std::vector<double> v)
{
	std::sort(v.begin(), v.end());
	return 0.5 * (v[(v.size() - 1) / 2] + v[v.size() / 2]);
}

// P(Binomial(n, 1/2) <= k). Here n <= 64, so a short recurrence is sufficient.
inline double Tail(int n, int k)
{
	if (k < 0) return 0;
	double term = std::ldexp(1.0, -n), sum = term;
	for (int i = 1; i <= k; ++i)
	{
		term *= double(n - i + 1) / i;
		sum += term;
	}
	return sum;
}

struct Pairs
{
	std::vector<double> control, probes, ratios;
	int wins = 0, losses = 0;

	void Add(double a, double b)
	{
		if (!(a >= 0 && b >= 0 && std::isfinite(a) && std::isfinite(b)))
			throw std::runtime_error("Invalid paired observation.");
		wins += a > b;
		losses += a < b;
		control.push_back(a);
		probes.push_back(b);
		ratios.push_back(a == b ? 1 : a / b);
	}

	void Report(const char* title) const
	{
		constexpr int tests = 4;
		const int n = int(ratios.size());
		const auto p = std::min(1.0, 2 * Tail(wins + losses, std::min(wins, losses)));
		auto order = ratios;
		std::sort(order.begin(), order.end());
		// Drop k values at either end. The probability of missing the
		// population median is at most 2 * P(Bin(n, 0.5) <= k-1).
		int k = 0;
		while (k < n / 2 && 2 * Tail(n, k) <= 0.05 / tests) ++k;
		if (!k) throw std::logic_error("Too few pairs for a finite interval.");
		std::cout << std::setprecision(7) << title << " medians " << Median(control) << " vs " << Median(probes)
		          << ", paired ratio " << Median(ratios) << " [" << order[k - 1] << ", " << order[n - k]
		          << "], W/L/T " << wins << "/" << losses << "/" << n - wins - losses
		          << ", p " << p << ", adjusted p " << std::min(1.0, tests * p) << '\n';
	}
};
} // namespace Study

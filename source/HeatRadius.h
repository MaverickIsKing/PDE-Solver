#pragma once
#include <cstddef>

namespace HeatBall
{
// Radius of Brownian motion from the center of a unit ball given survival.
// A single quantile couples the interior samples at all observation times.
class SurvivorRadius
{
public:
	explicit SurvivorRadius(double probability); // Quantile in [0, 1].
	double At(double time) const;
	static std::size_t TableBytes();

private:
	const float* column;
	double blend;
};
} // namespace HeatBall

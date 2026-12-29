#pragma once
#include <cstddef>

// First exit from a 3D unit ball with generator Delta, conditioned on the
// exit direction. Physical times must be scaled by diffusivity/radius^2.
namespace HeatBall
{
struct Value
{
	double cdf, density;
};

// Keep the spatial stencil fixed across all observation times for this exit.
class Law
{
public:
	// r = distance from center, cosine = angle cosine between start and exit.
	Law(double r, double cosine);
	Value Evaluate(double time) const;
	double Quantile(double probability) const;
	static std::size_t TableBytes();
	// At this time even the largest conditional tail rounds away in float.
	static constexpr double Saturation = 2.25;

private:
	struct Knot { float cdf, density; };
	struct Table;
	const Knot* rows[4];
	double weights[4];
	Value At(int index) const;
};

// Direct expansion for verification. Does not use the lookup table.
Value Spectral(double r, double cosine, double time);
} // namespace HeatBall

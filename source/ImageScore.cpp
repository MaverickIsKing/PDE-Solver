#include "ImageScore.h"
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

// Sum squared differences over the three displayed RGB channels, in [0,1] units.
double ImageScore::Difference(uint32_t a, uint32_t b)
{
	double sum = 0;
	for (int k = 0; k <= 16; k += 8)
	{
		const int d = int((a >> k) & 255) - int((b >> k) & 255);
		sum += d * d;
	}
	return sum / (255 * 255);
}

void ImageScore::Add(const ImageScore& score)
{
	pixels += score.pixels;
	foreground += score.foreground;
	windows += score.windows;
	squared += score.squared;
	foregroundSquared += score.foregroundSquared;
	similarity += score.similarity;
}

double ImageScore::PSNR(bool full) const
{
	const auto n = full ? pixels : foreground;
	if (!n) throw std::logic_error("No pixels to score.");
	const double error = full ? squared : foregroundSquared;
	return error ? 10 * std::log10(3.0 * n / error) : std::numeric_limits<double>::infinity();
}

double ImageScore::SSIM() const
{
	if (!windows) throw std::logic_error("No complete foreground windows for SSIM.");
	return similarity / windows;
}

namespace
{
double Luma(uint32_t p)
{
	return (0.299 * ((p >> 16) & 255) + 0.587 * ((p >> 8) & 255) + 0.114 * (p & 255)) / 255.0;
}

struct Moments
{
	double x = 0, y = 0, xx = 0, yy = 0, xy = 0;
	void Add(const Moments& v, double w)
	{
		x += w * v.x;
		y += w * v.y;
		xx += w * v.xx;
		yy += w * v.yy;
		xy += w * v.xy;
	}
	double Similarity() const
	{
		constexpr double C1 = 0.01 * 0.01, C2 = 0.03 * 0.03;
		return ((2 * x * y + C1) * (2 * (xy - x * y) + C2)) /
		       ((x * x + y * y + C1) * (xx - x * x + yy - y * y + C2));
	}
};
} // namespace

ImageScore ImageScore::Compare(const std::vector<uint32_t>& image, const std::vector<uint32_t>& target,
                               const std::vector<float>& coverage, int side)
{
	if (side < 11 || side > 2048 || image.size() != size_t(side) * side ||
	    image.size() != target.size() || coverage.size() != image.size())
		throw std::invalid_argument("Expected aligned images and coverage, at least 11 pixels wide.");

	// Single-scale luminance SSIM (Wang et al.), 11x11 Gaussian, sigma 1.5.
	// Apply the foreground mask to window centers only. Edges must retain
	// their actual background context. Use valid windows without padding.
	constexpr int R = 5;
	std::array<double, 2 * R + 1> kernel;
	double total = 0;
	for (int k = -R; k <= R; ++k)
		total += kernel[k + R] = std::exp(-k * k / (2 * 1.5 * 1.5));
	for (auto& w : kernel) w /= total;

	ImageScore score;
	score.pixels = image.size();
	std::vector<Moments> horizontal(image.size()), row(side);
	for (int y = 0; y < side; ++y)
	{
		for (int x = 0; x < side; ++x)
		{
			const int i = y * side + x;
			const double a = Luma(image[i]), b = Luma(target[i]);
			row[x] = {a, b, a * a, b * b, a * b};
		}
		for (int x = R; x < side - R; ++x)
			for (int k = -R; k <= R; ++k)
				horizontal[y * side + x].Add(row[x + k], kernel[k + R]);
	}
	for (int y = 0; y < side; ++y)
		for (int x = 0; x < side; ++x)
		{
			const int i = y * side + x;
			const double error = Difference(image[i], target[i]);
			score.squared += error;
			// Union of the rendered support and the photographed object.
			// Count dark surfaces and geometry missed by the splats.
			if (coverage[i] < 0.05f && Difference(target[i], 0) <= 0.12 * 0.12) continue;
			++score.foreground;
			score.foregroundSquared += error;
			if (x < R || x >= side - R || y < R || y >= side - R) continue;
			Moments moments;
			for (int k = -R; k <= R; ++k)
				moments.Add(horizontal[i + k * side], kernel[k + R]);
			++score.windows;
			score.similarity += moments.Similarity();
		}
	return score;
}

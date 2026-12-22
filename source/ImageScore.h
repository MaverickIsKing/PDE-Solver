#pragma once
#include <cstddef>
#include <cstdint>
#include <vector>

// Accumulate sums across cameras before taking the logarithm. All three
// methods use the same foreground pixels and the same SSIM window centers.
struct ImageScore
{
	std::size_t pixels = 0, foreground = 0, windows = 0;
	double squared = 0, foregroundSquared = 0, similarity = 0;

	static double Difference(uint32_t a, uint32_t b);
	static ImageScore Compare(const std::vector<uint32_t>& image, const std::vector<uint32_t>& target,
	                          const std::vector<float>& coverage, int side);
	void Add(const ImageScore& score);
	double PSNR(bool full = false) const;
	double SSIM() const;
};

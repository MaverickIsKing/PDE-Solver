#include "PDEImage.h"
#include <fstream>
#include <stdexcept>
namespace fs = std::filesystem;

void PDEImage::SaveBitmap(const fs::path& path, int side, const std::vector<uint32_t>& frame)
{
	SaveBitmap(path, side, side, frame);
}

void PDEImage::SaveBitmap(const fs::path& path, int width, int height, const std::vector<uint32_t>& frame)
{
	if (width <= 0 || width > 2048 || height <= 0 || height > 4096 || frame.size() != size_t(width) * height)
		throw std::invalid_argument("Invalid bitmap dimensions.");
	const unsigned stride = (3 * width + 3) & ~3u;
	std::vector<unsigned char> data(54 + stride * height, 0);
	auto put = [&](int off, unsigned x, int bytes = 4) {
		for (int i = 0; i < bytes; ++i)
			data[off + i] = static_cast<unsigned char>(x >> (8 * i));
	};
	data[0] = 'B';
	data[1] = 'M';
	put(2, static_cast<unsigned>(data.size()));
	put(10, 54);
	put(14, 40);
	put(18, width);
	put(22, height);
	put(26, 1, 2);
	put(28, 24, 2);
	put(34, stride * height);
	for (int row = 0; row < height; ++row)
		for (int col = 0; col < width; ++col)
			put(54 + (height - 1 - row) * stride + 3 * col, frame[row * width + col], 3);
	std::ofstream out(path, std::ios::binary);
	out.write(reinterpret_cast<const char*>(data.data()), data.size());
	out.close();
	if (!out)
		throw std::runtime_error("Cannot write " + path.string());
}

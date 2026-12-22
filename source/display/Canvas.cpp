#include "Canvas.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace
{
struct Glyph
{
	int advance, x, y, w, h;
	const char* coverage;
};
#include "FontData.inc"

const Glyph& Letter(unsigned char ch, Canvas::Font font)
{
	static const Glyph* fonts[] = {SMALL, VALUE, LABEL, TITLE};
	return fonts[font][(ch >= 32 && ch < 127 ? ch : '?') - 32];
}

uint32_t Blend(uint32_t a, uint32_t b, unsigned t)
{
	const auto channel = [=](int k) {
		return ((((a >> k) & 255) * (256 - t) + ((b >> k) & 255) * t + 128) >> 8) << k;
	};
	return 0xff000000u | channel(16) | channel(8) | channel(0);
}
} // namespace

Canvas::Canvas(int width, int height) : mWidth(width), mHeight(height)
{
	if (width <= 0 || height <= 0 || width > 8192 || height > 8192)
		throw std::invalid_argument("Invalid display dimensions.");
	mBuffer.resize(size_t(width) * height);
}

void Canvas::Fill(int x, int y, int w, int h, uint32_t color)
{
	const int left = std::max(0, x), right = std::min(mWidth, x + w);
	if (left >= right)
		return;
	for (int row = std::max(0, y); row < std::min(mHeight, y + h); ++row)
		std::fill_n(mBuffer.data() + row * mWidth + left, right - left, color);
}

int Canvas::Width(const std::string& text, Font font)
{
	int size = 0;
	for (unsigned char ch : text)
		size += Letter(ch, font).advance;
	return size;
}

void Canvas::Text(int x, int midY, const std::string& text, Font font, uint32_t color)
{
	for (unsigned char ch : text)
	{
		const auto& glyph = Letter(ch, font);
		const auto* a = glyph.coverage;
		for (int row = 0; row < glyph.h; ++row)
			for (int col = 0; col < glyph.w; ++col)
			{
				const int opacity = *a++ - 'A';
				const int i = x + glyph.x + col, j = midY + glyph.y + row;
				if (!opacity || i < 0 || j < 0 || i >= mWidth || j >= mHeight)
					continue;
				auto& pixel = mBuffer[j * mWidth + i];
				pixel = Blend(pixel, color, (opacity * 256 + 7) / 15);
			}
		x += glyph.advance;
	}
}

void Canvas::Image(int x, int y, int side, const std::vector<uint32_t>& image)
{
	if (x < 0 || y < 0 || side < 1 || side > mWidth - x || side > mHeight - y ||
	    image.size() != size_t(side) * side)
		throw std::invalid_argument("Unexpected image size.");
	for (int j = 0; j < side; ++j)
		std::copy_n(image.data() + j * side, side, mBuffer.data() + (y + j) * mWidth + x);
}

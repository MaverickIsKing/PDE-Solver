#pragma once
#include <cstdint>
#include <string>
#include <vector>

// CPU drawing primitives for the preview chrome. The model buffers
// and exported images never contain controls or text.
class Canvas
{
public:
	enum Font { SMALL, VALUE, LABEL, TITLE };
	Canvas(int width, int height);
	void Fill(int x, int y, int w, int h, uint32_t color);

	static int Width(const std::string& text, Font font);
	void Text(int x, int midY, const std::string& text, Font font, uint32_t color);
	void Image(int x, int y, int side, const std::vector<uint32_t>& image);
	const std::vector<uint32_t>& Pixels() const { return mBuffer; }

private:
	int mWidth, mHeight;
	std::vector<uint32_t> mBuffer;
};

#pragma once
#include "Common.h"
#include <filesystem>
#include <vector>

// Bilinear RGB sampling with mirrored edges, adapted from MaverickRenderer.
class Texture
{
public:
	static Texture CreateFromFile(const std::filesystem::path& path);
	Color Sample(Vector2f uv) const;

private:
	int mWidth = 0, mHeight = 0;
	std::vector<uint8_t> mData;
	Color GetPixel(int x, int y) const;
};

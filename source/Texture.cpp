#include "Texture.h"
#include <fstream>
#include <memory>
#include <stdexcept>

#define STB_IMAGE_IMPLEMENTATION
#define STBI_ONLY_PNG
#define STBI_ONLY_BMP
#define STBI_ONLY_JPEG
#define STBI_MAX_DIMENSIONS 8192
#include "stb_image.h"

Texture Texture::CreateFromFile(const std::filesystem::path& path)
{
	std::ifstream input(path, std::ios::binary | std::ios::ate);
	if (!input || input.tellg() <= 0 || input.tellg() > (128 << 20))
		throw std::runtime_error("Cannot read texture or file exceeds 128 MB: " + path.string());
	std::vector<uint8_t> encoded(static_cast<size_t>(input.tellg()));
	input.seekg(0);
	if (!input.read(reinterpret_cast<char*>(encoded.data()), encoded.size()))
		throw std::runtime_error("Incomplete texture file.");
	Texture texture;
	int channels;
	std::unique_ptr<stbi_uc, decltype(&stbi_image_free)> data(
	    stbi_load_from_memory(encoded.data(), int(encoded.size()), &texture.mWidth, &texture.mHeight, &channels, 3),
	    stbi_image_free);
	if (!data)
		throw std::runtime_error("Use a BMP, PNG or JPEG texture up to 8192 pixels per side.");
	texture.mData.assign(data.get(), data.get() + 3 * texture.mWidth * texture.mHeight);
	return texture;
}

Color Texture::GetPixel(int x, int y) const
{
	if (mData.empty()) throw std::invalid_argument("Load a texture before reading pixels.");
	const auto mirrorPadding = [](int v, int size) {
		v %= 2 * size;
		if (v < 0) v += 2 * size;
		return v < size ? v : 2 * size - v - 1;
	};
	const int index = 3 * (mirrorPadding(y, mHeight) * mWidth + mirrorPadding(x, mWidth));
	return Color(mData[index], mData[index + 1], mData[index + 2]) / 255.0f;
}

Color Texture::Sample(Vector2f uv) const
{
	if (mData.empty() || !std::isfinite(uv.x) || !std::isfinite(uv.y))
		throw std::invalid_argument("A valid texture and finite UV coordinates are required.");
	// Wavefront UVs start at the bottom left. Image rows start at the top.
	const float fx = std::fmod(uv.x, 2.0f) * mWidth - 0.5f;
	const float fy = (1 - std::fmod(uv.y, 2.0f)) * mHeight - 0.5f;
	const int x = int(std::floor(fx)), y = int(std::floor(fy));
	const auto a = glm::mix(GetPixel(x, y), GetPixel(x + 1, y), fx - x);
	const auto b = glm::mix(GetPixel(x, y + 1), GetPixel(x + 1, y + 1), fx - x);
	return glm::mix(a, b, fy - y);
}

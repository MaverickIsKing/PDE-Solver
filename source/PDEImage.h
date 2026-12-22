#pragma once
#include <filesystem>
#include <cstdint>
#include <vector>

namespace PDEImage
{
void SaveBitmap(const std::filesystem::path& path, int side, const std::vector<uint32_t>& frame);
void SaveBitmap(const std::filesystem::path& path, int width, int height, const std::vector<uint32_t>& frame);
}

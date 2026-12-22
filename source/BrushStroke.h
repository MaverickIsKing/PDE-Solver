#pragma once
#include <cstdint>

// Shared by the camera, editor and headless tests. Coordinates refer to
// pixel centers in the right-hand image, never to the resized window.
struct BrushStroke
{
	static constexpr int SIDE = 512, MAX_RADIUS = 64, WALKS = 128;
	static constexpr uint32_t PALETTE[] = {0xfff54b28, 0xff2685f5, 0xffffbe24, 0xff1fce95};
	int x0, y0, x, y, radius;
	uint32_t color;
	bool begin;
	bool erase = false;
	bool through = false;
};

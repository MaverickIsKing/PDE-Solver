#pragma once
#include "Camera.h"
#include "GaussianScene.h"
#include "OrbitCamera.h"
#include <string>

namespace GaussianCapture
{
// The interactive brush and the timed replay use the same starting pose.
inline constexpr OrbitCamera STUDIO_CAMERA{130, 40, 0.95, 3};
inline constexpr OrbitCamera PLANE_CAMERA{143, 29, 1.34};

struct View
{
	std::string id;
	Camera camera;
	std::vector<Color> rgb;
};

constexpr int SIZE = 380;
enum class Split { TRAIN, TEST };
std::vector<View> PlaneViews(const SceneObject& object, Split split, unsigned workers);
std::vector<View> LoadPlaneTest(const std::filesystem::path& directory);
std::vector<View> LoadViews(const std::filesystem::path& manifest);

struct Model
{
	GaussianScene scene;
	std::vector<double> confidence; // Relative training visibility in splat order.
};

// Direct splat input has no dependency on a triangle mesh or training set.
Model LoadModel(const std::filesystem::path& file);

// Fit view-independent splat colors using only the supplied training set.
// Keep evaluation images out of both the fit and the later diffusion step.
Model Fit(const SceneObject& object, size_t count, const std::vector<View>& training, unsigned workers);
} // namespace GaussianCapture

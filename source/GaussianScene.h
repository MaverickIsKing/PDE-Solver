#pragma once
#include "Common.h"
#include <filesystem>
#include <vector>

class SceneObject;

// 3DGS uses the constant real spherical harmonic Y_00 for its DC color.
struct Gaussian
{
	static constexpr float C0 = 0.28209479177387814f;
	Vector3f center{0}, scale{1};
	glm::quat rotation{1, 0, 0, 0};
	Color dc{0};
	float opacity = 1, boundary = 0, conductivity = 1;
	float logit = 0; // Keep saturated PLY logits for lossless opacity export.

	bool Active() const { return opacity >= 0.02f; }
	Color BaseColor() const { return Color(0.5f) + C0 * dc; }
	Matrix3x3d Covariance() const;
};

struct GaussianScene
{
	struct Bounds
	{
		Vector3d center;
		double radius; // Longest half-extent of the active centers.
	};
	std::vector<Gaussian> splats;
	// Coefficients above degree zero, interleaved RGB in harmonic order.
	std::vector<Color> harmonics;
	size_t Terms() const;
	Bounds GetBounds() const;
	Color DirectionalColor(size_t id, const Vector3f& direction) const;

	// Sample geometry and albedo without lighting for calibrated color fits.
	static GaussianScene SampleMesh(const SceneObject& object, size_t count);
	static GaussianScene FromMesh(const SceneObject& object, size_t count, unsigned workers = 1);
	static GaussianScene LoadPLY(const std::filesystem::path& path, std::vector<double>* confidence = nullptr);
	void SavePLY(const std::filesystem::path& path, const std::vector<Color>& dc,
	             const std::vector<double>& confidence = {}) const;
};

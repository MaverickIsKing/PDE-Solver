#pragma once
#include "GaussianRenderer.h"
#include "BrushStroke.h"
#include "PDESolver.h"
#include <cctype>
#include <filesystem>
#include <optional>
#include <thread>

namespace PDEApp
{
enum ProblemKind
{
	HARMONIC,
	POISSON,
	CONSTANT,
	SCREENED,
	ADVECTION,
	ANISOTROPIC,
	HEAT,
	GAUSSIAN,
	GAUSSIAN_VOLUME,
	RESTORE,
	COMPARE,
	EDIT
};

inline constexpr const char* problems[] = {"Harmonic", "Poisson", "Constant", "Screened Poisson",
                                "Advection-diffusion", "Anisotropic diffusion", "Heat equation",
                                "Gaussian graph heat", "Gaussian volume", "Gaussian color restoration",
                                "Gaussian view comparison", "Local color edit"};

namespace fs = std::filesystem;

inline const unsigned numThreads = std::max(1u, std::thread::hardware_concurrency());

struct Config
{
	unsigned workers = numThreads;
	fs::path meshDirectory, mesh, texture, sampleTexture, out = "field";
	bool clownfish = false;
	bool saveFiles = true; // Scripted runs keep their existing exports. Ask on each interactive run.
	int size = 128;
	std::optional<double> slice;
	ProblemKind kind = HARMONIC;
	double absorption = 4.0, drift = 2.0, diffusion = 4.0;
	PDESolver::Options options;
	int heatSize = 80;
	PDESolver::HeatOptions heat;

	int splats = 8192, colorSplats = 32768, comparisonSplats = 0, renderSize = 384;
	GaussianCamera camera;
	std::optional<Vector3d> source;
	double radius = 0.2, variation = 0.5;
	PDESolver::HeatOptions graph{1, 18, 31, {PDESolver::WALK_ON_PROBES, 64}};
	PDESolver::Options volume;

	PDESolver::Options colors{PDESolver::WALK_ON_PROBES, 64};
	PDESolver::Options comparison{PDESolver::WALK_ON_PROBES, 1};
	PDESolver::Options brush{PDESolver::WALK_ON_PROBES, BrushStroke::WALKS};
	BrushStroke dab{256, 256, 256, 256, 16, BrushStroke::PALETTE[0], true};
	int sweeps = 8;
	double noise = 0.16;
	std::optional<double> strength;
	double Strength() const
	{
		if (strength) return *strength;
		// No test noise means no known variance. Start with gentle smoothing.
		// Otherwise scale the penalty by the injected variance. Cap it at
		// the default experiment's strength to preserve narrow markings.
		if (kind == COMPARE || noise == 0) return 0.35;
		const double ratio = noise / 0.16;
		return std::clamp(3 * ratio * ratio, 1e-8, 3.0);
	}

	bool GaussianCase() const { return GraphCase() || kind == GAUSSIAN_VOLUME; }
	bool GraphCase() const { return kind == GAUSSIAN || kind == RESTORE || kind == COMPARE || kind == EDIT; }
	int& SplatCount() { return kind == COMPARE ? comparisonSplats : (kind == RESTORE ? colorSplats : splats); }
	bool IsStudio() const { return mesh == meshDirectory / "studio" / "socket.obj"; }
	bool IsPlane() const { return mesh == meshDirectory / "plane.obj"; }
	fs::path Models() const { return meshDirectory.parent_path() / "models"; }
	fs::path FittedModel() const { return Models() / (IsStudio() ? "studio.ply" : "plane.ply"); }
	bool IsBlub() const { return !sampleTexture.empty() && mesh.filename() == "blub.obj"; }
	bool IsPLY() const
	{
		std::string ext = mesh.extension().string();
		for (auto& ch : ext) ch = char(std::tolower(static_cast<unsigned char>(ch)));
		return ext == ".ply";
	}
	// Changing problems keeps each group's most recent settings.
	PDESolver::HeatOptions& TimeSettings() { return kind == GAUSSIAN ? graph : heat; }
	PDESolver::Options& Sampling()
	{
		if (kind == GAUSSIAN_VOLUME) return volume;
		if (kind == EDIT) return brush;
		if (kind == COMPARE) return comparison;
		if (kind == RESTORE) return colors;
		if (kind == HEAT || kind == GAUSSIAN) return TimeSettings().sampling;
		return options;
	}
};

// Terminal prompts and scripts share all settings and validation.
void SelectMesh(Config& c, const fs::path& file);
void SetOption(Config& c, const std::string& key, const std::string& value);
bool ParseYesNo(const std::string& answer);
bool ParseArguments(Config& c, int argc, char** argv);
bool WouldReplaceInput(const Config& c);
std::optional<bool> AskYesNo(const char* question);
bool AskMesh(Config& c);
bool AskProblem(Config& c);
bool AskSettings(Config& c, const AABB& box);
bool AskGaussian(Config& c);
bool AskSave(Config& c);
bool AskSamplingAndSave(Config& c);

bool RunMesh(Config& c, bool interactive);
bool RunEdit(Config& c, bool interactive);
void RunGaussian(Config& c, bool interactive);
} // namespace PDEApp

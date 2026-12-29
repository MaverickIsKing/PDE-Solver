#pragma once
#include "HeatPulse.h"
#include <algorithm>
#include <filesystem>
#include <optional>
#include <string>
#include <thread>

// The guided and scripted interfaces share settings and field validation.
namespace PDEConsole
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
	PULSE
};

inline constexpr const char* problems[] = {"1 Harmonic", "2 Poisson", "3 Constant", "4 Screened Poisson",
                                "5 Advection-diffusion", "6 Anisotropic diffusion", "7 Heat equation",
                                "8 Boundary heating"};

namespace fs = std::filesystem;

inline const unsigned numThreads = std::max(1u, std::thread::hardware_concurrency());

struct Config
{
	unsigned workers = numThreads;
	fs::path meshDirectory, mesh, out = "field";
	bool saveFiles = true; // Scripted runs keep their existing exports. Ask on each interactive run.
	int size = 128;
	std::optional<double> slice;
	ProblemKind kind = HARMONIC;
	double absorption = 4.0, drift = 2.0, diffusion = 4.0;
	PDESolver::Options options;
	int heatSize = 80;
	PDESolver::HeatOptions heat;
	HeatPulse::Schedule pulse;
	PDESolver::Options pulseSampling{PDESolver::SPACE_TIME_WALK_ON_PROBES, 128};

	// Keep the three method menus independent across guided runs.
	bool IsHeat() const { return kind == HEAT || kind == PULSE; }
	bool IsIntegrated() const
	{
		return IsHeat() && (kind == PULSE ? pulseSampling : heat.sampling).method == PDESolver::SPACE_TIME_WALK_ON_PROBES;
	}
	PDESolver::Options& Sampling() { return kind == PULSE ? pulseSampling : kind == HEAT ? heat.sampling : options; }
	const char* MethodName() const
	{
		if (IsIntegrated())
			return "ST-WoP";
		const auto& s = kind == PULSE ? pulseSampling : kind == HEAT ? heat.sampling : options;
		return s.method == PDESolver::WALK_ON_PROBES ? "WoP" : "WoS";
	}
};

void PrintHelp();
void ParseArguments(Config& c, int argc, char** argv);
void SetOption(Config& c, const std::string& key, const std::string& value);
bool ParseYesNo(const std::string& answer);

bool AskMesh(Config& c);
bool AskSettings(Config& c, const AABB& box);
std::optional<bool> AskYesNo(const char* question);
std::optional<bool> AskReplay(Config& c);
} // namespace PDEConsole

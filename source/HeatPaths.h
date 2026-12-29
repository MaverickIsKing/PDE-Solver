#pragma once
#include "SpaceTimeHeat.h"

// Private, time-independent representation shared by tracing and replay.
// Store the foot once per launch even when multiple probes use that path.
namespace HeatPaths
{
struct Exit
{
	Vector3d n;
	double invPdf;
	double delay; // Sum of R^2 * unit exit time strictly AFTER this exit.
	size_t path;
};

struct Probe
{
	double radiusSquared;
	std::vector<Exit> exits;
};

struct Query
{
	Vector3d position; // Local coordinates for a probe, world-space foot for the shell.
	size_t probe;
	static constexpr size_t SHELL = size_t(-1);
};

struct Cache
{
	std::vector<Probe> probes;
	std::vector<Query> queries;
	std::vector<Vector3d> feet;
	unsigned workers;
	SpaceTimeHeat::Stats stats;
};

std::shared_ptr<const Cache> Build(const PDESolver& solver, const std::vector<Vector3d>& points,
                                   const SpaceTimeHeat::Settings& settings);
} // namespace HeatPaths

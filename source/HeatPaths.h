#pragma once
#include "SpaceTimeHeat.h"

// Private, time-independent representation shared by tracing and replay.
// Store the foot once per launch even when multiple probes use that path.
namespace HeatPaths
{
// Relative tolerance for a walk inside a unit probe. The independent
// mesh projection tolerance is specified in world units.
inline constexpr double PROBE_SHELL = 1e-6;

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

// A step's clock runs from the beginning of its sphere to the mesh.
// Recording it backwards lets every probe visit share the same array.
struct Segment
{
	Vector3d center;
	double radius, remaining;
};

struct Interior
{
	std::vector<Vector3d> points;
	std::vector<std::vector<Segment>> paths;
	int walks;
	uint64_t seed;
};

struct Cache
{
	std::vector<Probe> probes;
	std::vector<Query> queries;
	std::vector<Vector3d> feet;
	std::unique_ptr<Interior> interior;
	unsigned workers;
	SpaceTimeHeat::Stats stats;
};

std::shared_ptr<const Cache> Build(const PDESolver& solver, const std::vector<Vector3d>& points,
                                   const SpaceTimeHeat::Settings& settings,
                                   SpaceTimeHeat::Storage storage = SpaceTimeHeat::Storage::Boundary);

void ValidateTimes(const std::vector<double>& times, double diffusivity);
} // namespace HeatPaths

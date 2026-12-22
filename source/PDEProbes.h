#pragma once
#include "Common.h"
#include <vector>

// Steady, variable-coefficient and heat walks share placement and lookup. The caller
// supplies the per-probe data needed by its own reconstruction.
namespace PDEProbes
{
struct Query
{
	size_t id;
	double distance;
};

struct Sphere
{
	Vector3d center;
	double radius;
	Vector3d GetLocalPosition(const Vector3d& p) const { return (p - center) / radius; }
	Vector3d World(const Vector3d& a) const { return center + radius * a; }
};

inline double PoissonDensity(const Vector3d& a, const Vector3d& n)
{
	const double d = glm::length(n - a);
	return (1 - glm::dot(a, a)) / (d * d * d);
}

// Bin probe projections in the yz plane for the slice. Each bin stores
// a superset of candidates. The final containment test always uses xyz.
template <typename Probe>
class Grid
{
private:
	static constexpr int GRID_SIZE = 48;
	std::vector<std::vector<size_t>> mBins{GRID_SIZE * GRID_SIZE};
	Vector3d mLow, mScale;
	int GetCell(double x, int axis) const
	{
		return int(std::clamp((x - mLow[axis]) * mScale[axis], 0.0, double(GRID_SIZE - 1)));
	}

	std::vector<Probe> mProbes;

public:
	template <typename MakeProbe>
	Grid(const std::vector<Vector3d>& points, std::vector<Query>& interior, MakeProbe makeProbe)
	{
		mLow = points.front();
		Vector3d high = mLow;
		for (const auto& p : points)
		{
			mLow = glm::min(mLow, p);
			high = glm::max(high, p);
		}
		for (int k = 0; k < 3; ++k)
			mScale[k] = high[k] > mLow[k] ? GRID_SIZE / (high[k] - mLow[k]) : 0;

		// Largest inscribed probes first. The inset avoids tangency to the mesh.
		std::stable_sort(interior.begin(), interior.end(),
		                 [](const Query& a, const Query& b) { return a.distance > b.distance; });
		for (const auto& q : interior)
			if (FindProbe(points[q.id]) == mProbes.size())
				Insert(makeProbe(points[q.id], 0.99 * q.distance));
	}
	const std::vector<Probe>& GetProbes() const { return mProbes; }
	std::vector<Probe>& GetProbes() { return mProbes; }

	const std::vector<size_t>& GetCandidates(const Vector3d& p) const
	{
		return mBins[GetCell(p.y, 1) * GRID_SIZE + GetCell(p.z, 2)];
	}
	size_t FindProbe(const Vector3d& p) const
	{
		size_t id = mProbes.size();
		double best = 0.60 * 0.60; // Only the inner 60% can start a jump.
		for (size_t i : GetCandidates(p))
		{
			const Vector3d a = mProbes[i].GetLocalPosition(p);
			const double d2 = glm::dot(a, a);
			if (d2 < best)
			{
				id = i;
				best = d2;
			}
		}
		return id;
	}

private:
	void Insert(const Probe& probe)
	{
		const auto& p = probe.center;
		const double radius = probe.radius;
		for (int y = GetCell(p.y - radius, 1); y <= GetCell(p.y + radius, 1); ++y)
			for (int z = GetCell(p.z - radius, 2); z <= GetCell(p.z + radius, 2); ++z)
				mBins[y * GRID_SIZE + z].push_back(mProbes.size());
		mProbes.push_back(probe);
	}
};
} // namespace PDEProbes

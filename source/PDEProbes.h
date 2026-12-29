#pragma once
#include "Common.h"
#include <vector>

// Both steady and heat walks use this placement and lookup. The caller
// supplies the per-probe data needed by its own reconstruction.
namespace PDEProbes
{
inline constexpr double MAX_OFFSET = 0.60; // Used by placement and the heat kernel table.

struct Query
{
	size_t id;
	double distance;
};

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
		{
			// Nearly coincident queries can make the reciprocal overflow.
			// A single bin is safe because containment still uses full xyz.
			const double extent = high[k] - mLow[k];
			mScale[k] = extent > GRID_SIZE / DBL_MAX ? GRID_SIZE / extent : 0;
		}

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
		double best = MAX_OFFSET * MAX_OFFSET;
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

#pragma once
#include "GaussianRGB.h"
#include "PDEThreads.h"

// These controls live only in the study. No numerical reference or full
// graph is built by the editor.
namespace Study
{
using RGB = std::vector<Vector3d>;
using Ids = std::vector<uint32_t>;
struct Dab
{
	Ids ids;
	RGB source;
};

inline double RMSE(const RGB& a, const RGB& b)
{
	if (a.size() != b.size() || a.empty()) throw std::logic_error("Invalid reference dimensions.");
	double sum = 0;
	for (size_t j = 0; j < a.size(); ++j)
	{
		const auto d = a[j] - b[j];
		sum += glm::dot(d, d);
	}
	if (!std::isfinite(sum)) throw std::runtime_error("Nonfinite numerical error.");
	return std::sqrt(sum / (3 * a.size()));
}

// Full-graph PCG solves the block diagonal RGB system to a checked error
// bound. A = M + lambda L has smallest eigenvalue >= the smallest mass.
// Therefore ||b - A*x||_2 / min(m) bounds the entire solution error.
class Reference
{
	struct Row { double mass, diagonal; size_t first; };
	std::vector<Row> rows;
	std::vector<GaussianGraph::Edge> edges;
	double minMass = DBL_MAX;

	void Multiply(const RGB& x, RGB& y) const
	{
		for (size_t i = 0; i < x.size(); ++i)
		{
			auto value = rows[i].diagonal * x[i];
			for (size_t k = rows[i].first; k < rows[i + 1].first; ++k)
				value -= edges[k].weight * x[edges[k].to];
			y[i] = value;
		}
	}

public:
	explicit Reference(const GaussianGraph& graph, unsigned workers)
	{
		PDEThreads::Run(graph.Size(), workers, [&](size_t id) { graph.Get(uint32_t(id)); });
		for (uint32_t i = 0; i < graph.Size(); ++i)
		{
			const auto& node = graph.Get(i);
			minMass = std::min(minMass, node.mass);
			rows.push_back({node.mass, node.mass + GaussianRGB::STRENGTH * node.degree, edges.size()});
			for (auto e : node.edges) edges.push_back({e.to, e.weight * GaussianRGB::STRENGTH});
		}
		rows.push_back({0, 0, edges.size()});
	}

	RGB Solve(const Dab& dab) const
	{
		const size_t n = rows.size() - 1;
		RGB b(n, Vector3d(0)), x(n, Vector3d(0)), direction(n, Vector3d(0)), product(n);
		for (size_t j = 0; j < dab.ids.size(); ++j)
			b[dab.ids[j]] = rows[dab.ids[j]].mass * dab.source[j];
		RGB r = b;
		double previous = 0;
		const double tol = 1e-8 * minMass;
		for (int step = 0; step < 1024; ++step)
		{
			double norm2 = 0, rz = 0;
			for (size_t i = 0; i < n; ++i)
			{
				const double rr = glm::dot(r[i], r[i]);
				norm2 += rr;
				rz += rr / rows[i].diagonal;
			}
			if (norm2 <= tol * tol)
			{
				Multiply(x, product);
				double check = 0;
				for (size_t i = 0; i < n; ++i)
				{
					const auto err = product[i] - b[i];
					check += glm::dot(err, err);
				}
				if (!(check <= tol * tol)) throw std::runtime_error("Reference residual drifted.");
				RGB selected;
				for (auto id : dab.ids) selected.push_back(x[id]);
				return selected;
			}
			const double beta = step ? rz / previous : 0;
			for (size_t i = 0; i < n; ++i)
				direction[i] = r[i] / rows[i].diagonal + beta * direction[i];
			Multiply(direction, product);
			double curvature = 0;
			for (size_t i = 0; i < n; ++i) curvature += glm::dot(direction[i], product[i]);
			const double alpha = rz / curvature;
			for (size_t i = 0; i < n; ++i)
			{
				x[i] += alpha * direction[i];
				r[i] -= alpha * product[i];
			}
			previous = rz;
		}
		throw std::runtime_error("Reference did not converge.");
	}
};
} // namespace Study

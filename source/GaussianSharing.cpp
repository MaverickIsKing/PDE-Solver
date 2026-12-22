#include "GaussianSharing.h"
#include <unordered_map>

namespace GaussianSharing
{
Usage Recipients(const GaussianGraph& graph, const std::vector<uint32_t>& ids,
                 const GaussianRGB::Routes& routes, int walks)
{
	if (walks < 1 || ids.size() != routes.size()) throw std::invalid_argument("Invalid path audit.");
	struct Recipient { size_t row, count; };
	struct Site
	{
		size_t paths = 0, last = 0;
		std::vector<Recipient> recipients;
	};
	std::unordered_map<uint32_t, Site> sites;
	Usage usage;
	std::vector<double> weight(ids.size()), total(ids.size()), beta(ids.size());
	for (size_t q = 0; q < routes.size(); ++q)
	{
		const auto& row = graph.Get(ids.at(q));
		beta[q] = 1 - row.mass / (row.mass + GaussianRGB::STRENGTH * row.degree);
		bool first = true;
		size_t paths = 0;
		for (auto j : routes[q])
		{
			if (j == GaussianRGB::END)
			{
				++paths;
				++usage.paths;
				first = true;
				continue;
			}
			auto& site = sites[j];
			if (first)
			{
				auto& r = site.recipients;
				if (r.empty() || r.back().row != q) r.push_back({q, 0});
				++r.back().count;
				first = false;
			}
			if (site.last != usage.paths + 1)
			{
				site.last = usage.paths + 1;
				++site.paths;
			}
		}
		if (!first || paths != (row.degree ? size_t(walks) : 0)) throw std::logic_error("Incomplete path log.");
	}

	// Sum all positive contributions reaching a given output on this
	// trajectory, then count that output only once, even across sites.
	size_t path = usage.paths + 1;
	std::vector<size_t> touched;
	for (const auto& route : routes)
		for (auto j : route)
		{
			if (j == GaussianRGB::END)
			{
				const auto n = touched.size();
				if (!n) throw std::logic_error("Trajectory never reached its own launch estimate.");
				usage.links += n;
				usage.multiple += n > 1;
				if (usage.histogram.size() <= n) usage.histogram.resize(n + 1);
				++usage.histogram[n];
				double sum = 0, squares = 0;
				for (auto q : touched)
				{
					total[q] += weight[q];
					sum += weight[q];
					squares += weight[q] * weight[q];
					weight[q] = 0;
				}
				usage.effective += sum * sum / squares;
				touched.clear();
				++path;
				continue;
			}
			auto& site = sites.at(j);
			if (site.last == path) continue;
			site.last = path;
			if (touched.empty()) usage.firstLinks += site.recipients.size();
			for (const auto& dest : site.recipients)
			{
				const size_t q = dest.row;
				if (!weight[q]) touched.push_back(q);
				weight[q] += beta[q] * dest.count / (double(walks) * site.paths);
			}
		}
	for (size_t q = 0; q < ids.size(); ++q)
		if (!(std::abs(beta[q] - total[q]) < 1e-9))
			throw std::logic_error("Path weights did not recover the nonlocal row mass.");
	return usage;
}
} // namespace GaussianSharing

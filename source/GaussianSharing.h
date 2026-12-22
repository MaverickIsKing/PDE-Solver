#pragma once
#include "GaussianRGB.h"

// Audit only. This reconstructs the coefficients from logged trajectories,
// independently of the solver's linked lists and parallel accumulation.
namespace GaussianSharing
{
struct Usage
{
	size_t paths = 0, links = 0, firstLinks = 0, multiple = 0;
	double effective = 0;
	std::vector<size_t> histogram;

	void Add(const Usage& u)
	{
		paths += u.paths;
		links += u.links;
		firstLinks += u.firstLinks;
		multiple += u.multiple;
		effective += u.effective;
		if (histogram.size() < u.histogram.size()) histogram.resize(u.histogram.size());
		for (size_t i = 0; i < u.histogram.size(); ++i) histogram[i] += u.histogram[i];
	}

	size_t Quantile(double q) const
	{
		size_t count = 0;
		for (size_t k = 0; k < histogram.size(); ++k)
		{
			count += histogram[k];
			if (count >= q * paths) return k;
		}
		return 0;
	}
};

Usage Recipients(const GaussianGraph& graph, const std::vector<uint32_t>& ids,
                 const GaussianRGB::Routes& routes, int walks);
} // namespace GaussianSharing

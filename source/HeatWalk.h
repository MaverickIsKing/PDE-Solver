#pragma once
#include "PDESolver.h"
#include "PDEProbes.h"
#include <atomic>
#include <future>

namespace HeatWalk
{
// Like the original renderer, workers claim independent pixels or paths.
// Keep seeds and output slots tied to the work index, never to a worker.
template <typename Function>
void ParallelFor(size_t count, unsigned workers, Function work)
{
	std::atomic<size_t> next{0};
	auto run = [&]() {
		for (;;)
		{
			const size_t i = next.fetch_add(1, std::memory_order_relaxed);
			if (i >= count)
				return;
			work(i);
		}
	};
	std::vector<std::future<void>> jobs;
	for (size_t i = 1; i < std::min<size_t>(workers, count); ++i)
		jobs.push_back(std::async(std::launch::async, run));
	run();
	for (auto& job : jobs)
		job.get();
}

void SolveProbes(const BVH& mesh, const PDESolver::HeatProblem& problem, const PDESolver::HeatOptions& options,
                 const std::vector<Vector3d>& points, std::vector<PDEProbes::Query>& interior,
                 const std::vector<double>& times, PDESolver::HeatResult& result);
} // namespace HeatWalk

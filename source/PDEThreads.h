#pragma once
#include <algorithm>
#include <atomic>
#include <cstddef>
#include <exception>
#include <thread>
#include <vector>

namespace PDEThreads
{
// Same loop as Renderer::RunRenderThread. Each thread claims the next
// pixel or path, and writes only the output that belongs to that index.
template <typename Function>
void Run(std::size_t count, unsigned workers, Function solve)
{
	const std::size_t numThreads = std::min<std::size_t>(workers, count);
	if (numThreads <= 1)
	{
		for (std::size_t i = 0; i < count; ++i)
			solve(i);
		return;
	}

	std::atomic<std::size_t> currentIndex{0};
	std::vector<std::exception_ptr> errors(numThreads);
	auto runSolveThread = [&](std::size_t id) {
		try
		{
			while (true)
			{
				const std::size_t index = currentIndex.fetch_add(1, std::memory_order_relaxed);
				if (index >= count)
					break;
				solve(index);
			}
		}
		catch (...)
		{
			currentIndex.store(count);
			errors[id] = std::current_exception();
		}
	};

	// Count the caller as one worker. Join before reading results or raising
	// an error, even if only some of the threads could start.
	std::vector<std::thread> solveThreads;
	solveThreads.reserve(numThreads - 1);
	try
	{
		for (std::size_t i = 1; i < numThreads; ++i)
			solveThreads.emplace_back(runSolveThread, i);
		runSolveThread(0);
	}
	catch (...)
	{
		currentIndex.store(count);
		errors[0] = std::current_exception();
	}
	for (auto& thread : solveThreads)
		thread.join();
	for (const auto& error : errors)
		if (error)
			std::rethrow_exception(error);
}
// Keep the renderer's dynamic work assignment, but let each atomic
// claim cover neighboring rows when the cost of one row is very small.
template <std::size_t Block, typename Function>
void RunRows(std::size_t count, unsigned workers, Function solve)
{
	static_assert(Block > 0);
	Run(count / Block + (count % Block != 0), workers, [&](std::size_t block) {
		const auto first = block * Block;
		const auto end = first + std::min(Block, count - first);
		for (std::size_t i = first; i < end; ++i) solve(i);
	});
}
} // namespace PDEThreads

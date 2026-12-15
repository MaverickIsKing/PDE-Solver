#include "CudaWalks.h"
#include "BVH.h"
#include "Kernel.h"
#include "ProbeData.h"
#include "Probes.h"
#include <cmath>
#include <limits>
#include <stdexcept>

namespace pde {
namespace {
cuda_detail::Vec pack(const Point& p) { return {p.x,p.y,p.z}; }

// Use the same candidate lists as the CPU. The device makes the final
// containment decision in 3D even though the lookup bins are projected.
cuda_detail::ProbeGrid flatten(const detail::Cover& cover) {
    static_assert(detail::Cover::side == 48 && detail::walkRatio == 0.60,
                  "Update the probe kernel when changing the CPU grid");
    constexpr auto maxIndex = std::numeric_limits<int>::max();
    if (cover.probes.size() > maxIndex)
        throw std::overflow_error("Too many CUDA probes");
    cuda_detail::ProbeGrid grid;
    grid.low = pack(cover.low);
    grid.scale = pack(cover.scale);
    for (const auto& b : cover.probes)
        grid.balls.push_back({pack(b.center),b.radius});
    grid.offsets.push_back(0);
    for (const auto& bin : cover.bins) {
        if (bin.size() > maxIndex - grid.ids.size())
            throw std::overflow_error("CUDA probe grid too large");
        for (auto i : bin) grid.ids.push_back(static_cast<int>(i));
        grid.offsets.push_back(static_cast<int>(grid.ids.size()));
    }
    return grid;
}
} // namespace

Result solveCuda(const BVH& domain, const std::vector<Point>& points,
                 const Options& options, BoundaryKind kind) {
    const Problem problem{[kind](const Point& p) {
        return benchmarkValue(kind,p.x,p.y,p.z);
    }, benchmarkSource(kind)};
    Result result;
    auto interior = detail::classify(domain,problem,points,options,result);
    if (interior.empty()) return result;
    if (interior.size() > std::numeric_limits<std::uint64_t>::max()/options.walks)
        throw std::overflow_error("Too many CUDA paths");

    const auto& mesh = domain.FlattenBoundary();
    if (options.method == Method::Spheres) {
        // Reuse the first closest point across all paths starting at this query.
        std::vector<cuda_detail::Origin> origins;
        origins.reserve(interior.size());
        for (const auto& q : interior) origins.push_back({pack(points[q.id]),pack(q.foot)});
        const auto means = cuda_detail::run(mesh,origins,options.walks,
                                            options.epsilon,options.seed,kind);
        for (std::size_t i=0; i<interior.size(); ++i)
            result.values[interior[i].id] = means.at(i);
        result.paths = std::uint64_t(origins.size()) * options.walks;
        return result;
    }

    auto cover = detail::placeProbes(points,interior);
    // The GPU traces paths. Merge the records on the host in path order so
    // that scheduling and batch size cannot change floating-point summation.
    auto collect = [&](const cuda_detail::Exit* exits, int count, double payoff) {
        if (count < 1 || !std::isfinite(payoff))
            throw std::runtime_error("Incomplete CUDA probe trajectory");
        for (int i=0; i<count; ++i) {
            const auto& e = exits[i];
            auto& b = cover.probes.at(e.probe);
            const Point n{e.direction.x,e.direction.y,e.direction.z};
            if (i == 0) b.starts.add(n,1,payoff);
            // The value at an intermediate exit only includes later source terms.
            b.all.add(n,e.invPdf,payoff-e.prefix);
        }
        ++result.paths;
        result.reused += count-1;
    };
    cuda_detail::runProbes(mesh,flatten(cover),options.walks,options.epsilon,
                           options.seed,kind,collect);
    if (result.paths != std::uint64_t(cover.probes.size()) * options.walks)
        throw std::runtime_error("Missing CUDA probe paths");
    detail::reconstruct(cover,problem,points,interior,result);
    return result;
}
} // namespace pde

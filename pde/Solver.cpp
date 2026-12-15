#include "Solver.h"
#include "Sampling.h"
#include "Probes.h"
#include "BVH.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace pde {
namespace detail {
std::vector<Query> classify(const BVH& mesh, const Problem& problem,
                            const std::vector<Point>& points, const Options& options,
                            Result& result) {
    if (!problem.boundary || !std::isfinite(problem.source) ||
        options.walks<1 || !std::isfinite(options.epsilon) || options.epsilon<=0)
        throw std::invalid_argument("Invalid PDE problem, walk budget or epsilon");

    result.values.resize(points.size());
    std::vector<Query> interior;
    for (size_t i=0; i<points.size(); ++i) {
        const auto& p = points[i];
        if (!std::isfinite(norm2(p))) throw std::invalid_argument("Non-finite query");
        Point foot;
        const double r = mesh.ClosestPoint(p,foot);
        if (r<=options.epsilon) result.values[i] = problem.boundary(foot);
        else if (!mesh.Contains(p)) throw std::invalid_argument("Query outside PDE domain");
        else interior.push_back({i,r,foot});
    }

    if (options.method == Method::Probes) result.startsOnly = result.values;
    return interior;
}

Cover placeProbes(const std::vector<Point>& points, std::vector<Query>& interior) {
    // Use the largest inscribed probes first. A small inset keeps launches
    // away from exact tangencies with the physical boundary.
    std::stable_sort(interior.begin(),interior.end(),
        [](const Query& a,const Query& b){ return a.distance>b.distance; });
    Cover cover(points);
    for (const auto& q : interior)
        if (cover.find(points[q.id]) == cover.probes.size())
            cover.insert(points[q.id],0.99*q.distance);
    return cover;
}

void reconstruct(const Cover& cover, const Problem& problem, const std::vector<Point>& points,
                 const std::vector<Query>& interior, Result& result) {
    result.probes = cover.probes.size();
    for (const auto& q : interior) {
        double weight=0, starts=0, all=0;
        for (size_t i : cover.candidates(points[q.id])) {
            const auto& b = cover.probes[i];
            const Point s = b.local(points[q.id]);
            const double t = 1-glm::length(s)/readRatio;
            if (t<=0) continue;
            const double w = t*t*(3-2*t);
            const double local = problem.source*b.radius*b.radius*(1-norm2(s))/6;
            starts += w*(b.starts.eval(s)+local);
            all += w*(b.all.eval(s)+local);
            weight += w;
        }
        if (weight<=0) throw std::logic_error("Probe coverage failure");
        result.startsOnly[q.id] = starts/weight;
        result.values[q.id] = all/weight;
    }
}
} // namespace detail

namespace {
using namespace detail;
constexpr int maxSteps = 10000;

struct Deposit {
    size_t id;
    Point direction;
    double invPdf, prefix;
};

double trace(Point p, const BVH& mesh, const Problem& problem, double eps,
             Sampler& rng, const Cover* cover, std::vector<Deposit>& path) {
    path.clear();
    double prefix = 0;
    for (int step=0; step<maxSteps; ++step) {
        Point foot;
        const double r = mesh.ClosestPoint(p,foot);
        if (r <= eps) return prefix + problem.boundary(foot);
        if (cover) {
            const size_t i = cover->find(p);
            if (i < cover->probes.size()) {
                const auto& b = cover->probes[i];
                const Point a = b.local(p), n = rng.exit(a);
                const double d = glm::length(n-a);
                // For -Delta u = f, the local zero-boundary solution is
                // f*(R^2-|p-c|^2)/6. The sampled exit has its own new suffix.
                prefix += problem.source*b.radius*b.radius*(1-norm2(a))/6;
                path.push_back({i,n,d*d*d/(1-norm2(a)),prefix});
                p = b.center + n*b.radius;
                continue;
            }
        }
        // Centered WoS is also the fallback outside probe coverage.
        prefix += problem.source*r*r/6;
        p += r*rng.uniform();
    }
    throw std::runtime_error("A walk reached the step limit. Check the mesh and epsilon.");
}

} // namespace

Result solve(const BVH& mesh, const Problem& problem,
             const std::vector<Point>& points, const Options& options) {
    Result result;
    auto interior = detail::classify(mesh,problem,points,options,result);

    Sampler rng(options.seed);
    std::vector<Deposit> path;
    if (options.method == Method::Spheres) {
        for (const auto& q : interior) {
            double total = 0;
            for (int i=0; i<options.walks; ++i)
                total += trace(points[q.id],mesh,problem,options.epsilon,rng,nullptr,path);
            result.values[q.id] = total/options.walks;
            result.paths += options.walks;
        }
        return result;
    }

    if (interior.empty()) return result;
    auto cover = detail::placeProbes(points,interior);

    for (auto& b : cover.probes) {
        for (int j=0; j<options.walks; ++j) {
            const Point n = rng.uniform();
            const double payoff = trace(b.center+b.radius*n,mesh,problem,
                                        options.epsilon,rng,&cover,path);
            b.starts.add(n,1,payoff);
            b.all.add(n,1,payoff);
            ++result.paths;
            // A deposit estimates u at the exit. Remove all source terms
            // collected before that exit. For Laplace every prefix is zero.
            for (const auto& d : path)
                cover.probes[d.id].all.add(d.direction,d.invPdf,payoff-d.prefix);
            result.reused += path.size();
        }
    }

    detail::reconstruct(cover,problem,points,interior,result);
    return result;
}
} // namespace pde

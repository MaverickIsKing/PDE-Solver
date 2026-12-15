#pragma once

#include "Solver.h"
#include <algorithm>
#include <cmath>
#include <cstddef>

namespace pde::detail {
// The two backends share geometry checks, probe placement, the paired
// estimator and the final reconstruction. Only path generation changes.
using std::size_t;
constexpr double walkRatio = 0.60, readRatio = 0.90;
struct Query { size_t id; double distance; Point foot; };

inline double norm2(const Point& x) { return glm::dot(x,x); }

// The degree-2 spherical harmonic addition formula for a local query s
// and unit exit n is 1 + 3(s.n) + (5/2)(3(s.n)^2 - |s|^2).
// Accumulating its moments makes evaluation independent of the walk count.
struct Moments {
    double mass = 0;
    Point linear{0};
    glm::dmat3 quadratic{0};

    void add(const Point& n, double weight) {
        mass += weight;
        linear += weight*n;
        quadratic += glm::outerProduct(n,n)*weight;
    }
    double higher(const Point& s) const {
        return 3*glm::dot(linear,s) +
               2.5*(3*glm::dot(s,quadratic*s) - norm2(s)*mass);
    }
};

struct Cache {
    Moments value, weight;
    void add(const Point& n, double invPdf, double payoff) {
        value.add(n,invPdf*payoff);
        weight.add(n,invPdf);
    }
    double eval(const Point& s) const {
        // Self-normalize the constant term. Subtract it before reconstructing
        // higher modes so that even a sparsely sampled constant stays flat.
        const double mean = value.mass/weight.mass;
        return mean + (value.higher(s)-mean*weight.higher(s))/weight.mass;
    }
};

struct Probe {
    Point center;
    double radius;
    Cache starts{}, all{};
    Point local(const Point& p) const { return (p-center)/radius; }
};

// Bin probe projections in the yz plane for the slice viewer. Each bin stores
// a superset of candidates. The final containment test always uses xyz.
struct Cover {
    static constexpr int side = 48;
    std::vector<std::vector<size_t>> bins{side*side};
    Point low, scale;
    int cell(double x, int axis) const {
        return int(std::clamp((x-low[axis])*scale[axis],0.0,double(side-1)));
    }

    std::vector<Probe> probes;
    explicit Cover(const std::vector<Point>& points) {
        low = points.front();
        Point high = low;
        for (const auto& p : points) {
            low = glm::min(low,p);
            high = glm::max(high,p);
        }
        for (int k=0; k<3; ++k)
            scale[k] = high[k]>low[k] ? side/(high[k]-low[k]) : 0;
    }
    const std::vector<size_t>& candidates(const Point& p) const {
        return bins[cell(p.y,1)*side + cell(p.z,2)];
    }
    void insert(const Point& p, double radius) {
        for (int y=cell(p.y-radius,1); y<=cell(p.y+radius,1); ++y)
            for (int z=cell(p.z-radius,2); z<=cell(p.z+radius,2); ++z)
                bins[y*side+z].push_back(probes.size());
        probes.push_back({p,radius});
    }
    size_t find(const Point& p) const {
        size_t id = probes.size();
        double best = walkRatio*walkRatio;
        for (size_t i : candidates(p)) {
            const double d2 = norm2(probes[i].local(p));
            if (d2 < best) { id = i; best = d2; }
        }
        return id;
    }
};

std::vector<Query> classify(const BVH& mesh, const Problem& problem,
                            const std::vector<Point>& points, const Options& options,
                            Result& result);
Cover placeProbes(const std::vector<Point>& points, std::vector<Query>& interior);
void reconstruct(const Cover& cover, const Problem& problem, const std::vector<Point>& points,
                 const std::vector<Query>& interior, Result& result);
} // namespace pde::detail

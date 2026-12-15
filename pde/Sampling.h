#pragma once

#include "Solver.h"
#include <algorithm>
#include <cmath>
#include <random>

namespace pde {
// Each solve owns its RNG. Drawing from the high 53 bits makes seeded runs
// independent of the library's implementation of uniform_real_distribution.
class Sampler {
    std::mt19937_64 rng;
    double unit() { return static_cast<double>(rng() >> 11) * 0x1.0p-53; }

    Point direction(double z) {
        const double phi = 6.283185307179586 * unit();
        const double r = std::sqrt(std::max(0.0, 1.0-z*z));
        return {r*std::cos(phi), r*std::sin(phi), z};
    }

public:
    explicit Sampler(std::uint64_t seed) : rng(seed) {}
    Point uniform() { return direction(2.0*unit()-1.0); }

    // For |a| < 1 the first exit n on the unit sphere has density
    // (1-|a|^2)/|n-a|^3 relative to uniform surface probability.
    Point exit(const Point& a) {
        const double r = glm::length(a);
        if (r == 0) return uniform();
        const Point w = a/r;
        const Point axis = std::abs(w.x)<0.8 ? Point(1,0,0) : Point(0,1,0);
        const Point u = glm::normalize(glm::cross(w,axis));
        const double b = 2*unit()-1, t = 1+r*b;
        // Invert the polar CDF. This equals (1+r^2-((1-r^2)/t)^2)/(2r)
        // with the small factor r cancelled before floating-point evaluation.
        const double z = (2*b*(1+r*r)+r*(3+b*b+r*r*(b*b-1)))/(2*t*t);
        const Point d = direction(std::clamp(z,-1.0,1.0));
        return u*d.x + glm::cross(w,u)*d.y + w*d.z;
    }
};
} // namespace pde

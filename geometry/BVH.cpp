#include "BVH.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace {
using Point = glm::dvec3;
Point load(const double* v) { return {v[0], v[1], v[2]}; }
double square(Point v) { return glm::dot(v, v); }

// Use the perpendicular projection if it is on the bounded face. Otherwise
// the closest point is on an edge, possibly at one of its vertices.
Point projectTriangle(Point p, const FlatTriangle& t) {
    const Point a = load(t.a), b = load(t.b), c = load(t.c);
    const Point n = glm::cross(b-a, c-a);
    const auto insideEdge = [&](Point u, Point v) {
        return glm::dot(glm::cross(v-u, p-u), n) >= 0;
    };
    if (insideEdge(a,b) && insideEdge(b,c) && insideEdge(c,a))
        return p - n * (glm::dot(p-a, n) / square(n));

    const auto onSegment = [&](Point u, Point v) {
        const Point e = v-u;
        return u + e * glm::clamp(glm::dot(p-u, e) / square(e), 0.0, 1.0);
    };
    Point best = onSegment(a,b);
    for (const Point& q : {onSegment(b,c), onSegment(c,a)})
        if (square(q-p) < square(best-p)) best = q;
    return best;
}

// Orient the triangle in the yz projection and use half-open edges so a
// +X ray through a shared diagonal counts the intersection exactly once.
bool crossesPositiveX(Point p, const FlatTriangle& t) {
    const Point a = load(t.a);
    Point b = load(t.b), c = load(t.c);
    Point n = glm::cross(b-a, c-a);
    if (n.x == 0) return false;
    if (n.x < 0) {
        std::swap(b,c);
        n = -n;
    }
    if (glm::dot(n, a-p) <= 0) return false;

    const auto covered = [&](Point u, Point v) {
        // Use the same determinant order on both adjacent faces to prevent
        // inconsistent rounding near an edge.
        const bool forward = u.z < v.z || (u.z == v.z && u.y < v.y);
        if (!forward) std::swap(u,v);
        const double side = (v.y-u.y)*(p.z-u.z) - (v.z-u.z)*(p.y-u.y);
        return forward ? side >= 0 : side < 0;
    };
    return covered(a,b) && covered(b,c) && covered(c,a);
}
} // namespace

BVH::BVH(std::vector<FlatTriangle> triangles) {
    if (triangles.empty() || triangles.size() > std::numeric_limits<int>::max())
        throw std::invalid_argument("Invalid PDE triangle count");
    for (const auto& t : triangles) {
        const Point a = load(t.a);
        const double area2 = square(glm::cross(load(t.b)-a, load(t.c)-a));
        if (!std::isfinite(area2) || area2 <= 0)
            throw std::invalid_argument("PDE boundary requires finite, nondegenerate triangles");
    }
    boundary.triangles = std::move(triangles);
    // Median splits at count > 3 give at least two faces per non-root leaf,
    // so even including interiors there are no more nodes than faces.
    boundary.nodes.reserve(boundary.triangles.size());
    build(0, static_cast<int>(boundary.triangles.size()));
}

void BVH::build(int begin, int count) {
    const auto first = boundary.triangles.begin() + begin;
    const auto last = first + count;
    Point lo = load(first->a), hi = lo;
    for (auto it = first; it != last; ++it) {
        for (const double* v : {it->a, it->b, it->c}) {
            lo = glm::min(lo, load(v));
            hi = glm::max(hi, load(v));
        }
    }

    // Allocate the parent first so descending the tree takes one increment.
    const auto index = boundary.nodes.size();
    FlatNode node{};
    for (int k = 0; k < 3; ++k) {
        node.lo[k] = lo[k];
        node.hi[k] = hi[k];
    }
    if (count <= 3) {
        node.begin = begin;
        node.count = count;
    }
    boundary.nodes.push_back(node);
    if (!node.count) {
        const Point span = hi-lo;
        int axis = span.y > span.x ? 1 : 0;
        if (span.z > span[axis]) axis = 2;
        const auto key = [axis](const FlatTriangle& t) {
            return t.a[axis] + t.b[axis] + t.c[axis];
        };
        const int left = count / 2;
        std::nth_element(first, first+left, last,
                         [&](const auto& a, const auto& b) { return key(a) < key(b); });
        build(begin, left);
        build(begin+left, count-left);
    }
    boundary.nodes[index].escape = static_cast<int>(boundary.nodes.size());
}

AABB BVH::GetBounds() const {
    const auto& root = boundary.nodes.front();
    return {load(root.lo), load(root.hi)};
}

double BVH::ClosestPoint(const Point& p, Point& nearest) const {
    double best2 = std::numeric_limits<double>::infinity();
    closestNode(0, p, best2, nearest);
    return std::sqrt(best2);
}

void BVH::closestNode(int index, const Point& p, double& best2, Point& nearest) const {
    const auto& nodes = boundary.nodes;
    const FlatNode& node = nodes[index];
    if (node.count) {
        for (int i = node.begin; i < node.begin + node.count; ++i) {
            const Point q = projectTriangle(p, boundary.triangles[i]);
            const double d2 = square(q-p);
            if (d2 < best2) {
                best2 = d2;
                nearest = q;
            }
        }
        return;
    }

    // The distance to each box bounds the distance to every face inside.
    // Visit the nearer box first to tighten the upper bound before pruning.
    const auto distance2 = [&](const FlatNode& box) {
        return square(glm::clamp(p, load(box.lo), load(box.hi)) - p);
    };
    int a = index+1, b = nodes[a].escape;
    double da = distance2(nodes[a]), db = distance2(nodes[b]);
    if (da > db) {
        std::swap(a,b);
        std::swap(da,db);
    }
    if (da < best2) closestNode(a, p, best2, nearest);
    if (db < best2) closestNode(b, p, best2, nearest);
}

bool BVH::Contains(const Point& p) const {
    bool odd = false;
    for (int i = 0; i < boundary.nodes.front().escape;) {
        const FlatNode& box = boundary.nodes[i];
        if (p.x >= box.hi[0] || p.y < box.lo[1] || p.y > box.hi[1] ||
            p.z < box.lo[2] || p.z > box.hi[2]) {
            i = box.escape; // The entire subtree misses the positive-X ray.
            continue;
        }
        for (int j = box.begin; j < box.begin + box.count; ++j)
            odd ^= crossesPositiveX(p, boundary.triangles[j]);
        ++i;
    }
    return odd;
}

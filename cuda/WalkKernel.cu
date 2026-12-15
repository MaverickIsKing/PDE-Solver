#include <cuda_runtime.h>
#include <math_constants.h>
#include <curand_kernel.h>
#include "Kernel.h"
#include "ProbeKernel.h"
#include <limits>
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace pde {
bool cudaAvailable(std::string& reason, bool* noDevice) {
    int devices = 0;
    const cudaError_t status = cudaGetDeviceCount(&devices);
    if (noDevice) *noDevice = status == cudaErrorNoDevice || (status == cudaSuccess && devices == 0);
    if (status != cudaSuccess)
        reason = std::string("cudaGetDeviceCount failed (") + cudaGetErrorName(status) +
                 "): " + cudaGetErrorString(status);
    else if (devices == 0) reason = "No CUDA device found";
    else reason.clear();
    return status == cudaSuccess && devices > 0;
}

namespace cuda_detail {
namespace {
void check(cudaError_t status, const char* operation) {
    if (status != cudaSuccess)
        throw std::runtime_error(std::string(operation) + " failed: " + cudaGetErrorString(status));
}

template<class T>
struct Buffer {
    T* ptr = nullptr;
    explicit Buffer(std::size_t count) {
        check(cudaMalloc(reinterpret_cast<void**>(&ptr),count*sizeof(T)), "cudaMalloc");
    }
    Buffer(const Buffer&) = delete;
    Buffer& operator=(const Buffer&) = delete;
    ~Buffer() { cudaFree(ptr); }
    void upload(const T* src, std::size_t count) {
        check(cudaMemcpy(ptr,src,count*sizeof(T),cudaMemcpyHostToDevice), "CUDA upload");
    }
};

// One Philox subsequence per global path. Changing launch geometry or batch
// size cannot change a walk's random numbers.
__global__ void trace(const FlatNode* nodes, const FlatTriangle* triangles,
                      const Origin* origins, int count, std::uint64_t offset,
                      int walks, double epsilon, std::uint64_t seed,
                      BoundaryKind kind, double* payoffs) {
    const int id = blockIdx.x*blockDim.x + threadIdx.x;
    if (id >= count) return;
    const std::uint64_t path = offset + id;
    const Origin origin = origins[path/walks - offset/walks];
    Vec p = origin.p, foot = origin.foot;
    double r2 = square(p-foot), source = 0;
    curandStatePhilox4_32_10_t rng;
    curand_init(seed,path,0,&rng);
    for (int step=0; step<10000; ++step) {
        const double r = sqrt(r2);
        if (r <= epsilon) {
            payoffs[id] = source + benchmarkValue(kind,foot.x,foot.y,foot.z);
            return;
        }
        // In 3D the Poisson contribution at the center is exactly f*r^2/6.
        source += benchmarkSource(kind)*r2/6.0;
        const double z = 2*curand_uniform_double(&rng)-1;
        const double phi = 6.283185307179586*curand_uniform_double(&rng);
        const double s = sqrt(fmax(0.0,1-z*z));
        double sn, cs;
        sincos(phi,&sn,&cs);
        p = p + Vec{s*cs,s*sn,z}*r;
        r2 = closestSquared(p,foot,nodes,triangles);
    }
    payoffs[id] = CUDART_NAN; // The host fails the solve, never averages a truncated path.
}
// Per-path Philox sequences let us replay an overflowing trajectory exactly.
struct Philox {
    curandStatePhilox4_32_10_t state;
    __device__ double unit() { return curand_uniform_double(&state); }
};

__global__ void traceProbes(const FlatNode* nodes, const FlatTriangle* faces,
                            GridView grid, int n, std::uint64_t offset, int walks,
                            double epsilon, std::uint64_t seed, BoundaryKind kind,
                            Exit* entries, int limit, ProbeResult* results) {
    const int id = blockIdx.x*blockDim.x + threadIdx.x;
    if (id >= n) return;
    Philox rng;
    const std::uint64_t path = offset + id;
    curand_init(seed,path,0,&rng.state);
    results[id] = traceProbe(nodes,faces,grid,static_cast<int>(path/walks),epsilon,
                             kind,rng,entries+id,limit,n);
}
} // namespace

std::vector<double> run(const FlatBoundary& mesh, const std::vector<Origin>& origins,
                        int walks, double epsilon, std::uint64_t seed, BoundaryKind kind) {
    Buffer<FlatNode> nodes(mesh.nodes.size());
    Buffer<FlatTriangle> faces(mesh.triangles.size());
    nodes.upload(mesh.nodes.data(),mesh.nodes.size());
    faces.upload(mesh.triangles.data(),mesh.triangles.size());

    // Bounded working buffers also limit individual kernel runtimes on
    // Windows display GPUs. A query may span several consecutive batches.
    constexpr int capacity = 32768, threads = 128;
    Buffer<Origin> starts(std::min<std::size_t>(origins.size(),capacity));
    Buffer<double> output(capacity);
    std::vector<double> batch(capacity), means(origins.size(),0.0);
    const auto total = std::uint64_t(origins.size())*walks;
    for (std::uint64_t offset=0; offset<total;) {
        const int n = static_cast<int>(std::min<std::uint64_t>(capacity,total-offset));
        const auto begin = offset/walks;
        const auto end = (offset+n-1)/walks + 1;
        starts.upload(origins.data()+begin,end-begin);
        trace<<<(n+threads-1)/threads,threads>>>(nodes.ptr,faces.ptr,starts.ptr,n,offset,
                                                 walks,epsilon,seed,kind,output.ptr);
        check(cudaGetLastError(), "CUDA WoS kernel launch");
        check(cudaMemcpy(batch.data(),output.ptr,n*sizeof(double),cudaMemcpyDeviceToHost),
              "CUDA WoS kernel or download");
        // Sum paths in a fixed order rather than using floating-point atomics.
        for (int i=0; i<n; ++i) {
            if (!std::isfinite(batch[i]))
                throw std::runtime_error("CUDA walk failed or exceeded 10000 steps. Check mesh and epsilon.");
            means[(offset+i)/walks] += batch[i];
        }
        offset += n;
    }
    for (double& sum : means) sum /= walks;
    return means;
}

void runProbes(const FlatBoundary& mesh, const ProbeGrid& grid, int walks,
               double epsilon, std::uint64_t seed, BoundaryKind kind,
               const Collect& collect) {
    if (grid.balls.empty()) return;
    if (walks < 1 || grid.offsets.size() != 48*48+1 || grid.ids.empty() ||
        grid.balls.size() > std::numeric_limits<int>::max())
        throw std::invalid_argument("Invalid CUDA probe grid or walk count");

    Buffer<FlatNode> nodes(mesh.nodes.size());
    Buffer<FlatTriangle> faces(mesh.triangles.size());
    Buffer<int> offsets(grid.offsets.size()), ids(grid.ids.size());
    Buffer<Ball> balls(grid.balls.size());
    nodes.upload(mesh.nodes.data(),mesh.nodes.size());
    faces.upload(mesh.triangles.data(),mesh.triangles.size());
    offsets.upload(grid.offsets.data(),grid.offsets.size());
    ids.upload(grid.ids.data(),grid.ids.size());
    balls.upload(grid.balls.data(),grid.balls.size());
    const GridView view{grid.low,grid.scale,offsets.ptr,ids.ptr,balls.ptr};

    // Keep the exit buffer at 6 MiB, independent of mesh and total path count.
    // Longer trajectories trade batch width for more slots per path.
    constexpr int slots = 131072, initialLimit = 32, maxLimit = 10001, threads = 128;
    Buffer<Exit> entries(slots);
    Buffer<ProbeResult> output(slots/initialLimit);
    std::vector<Exit> batch(slots), path(maxLimit);
    std::vector<ProbeResult> results(slots/initialLimit);
    const auto total = std::uint64_t(grid.balls.size())*walks;
    int limit = initialLimit;
    for (std::uint64_t offset=0; offset<total;) {
        const int n = static_cast<int>(std::min<std::uint64_t>(slots/limit,total-offset));
        traceProbes<<<(n+threads-1)/threads,threads>>>(nodes.ptr,faces.ptr,view,n,offset,
                          walks,epsilon,seed,kind,entries.ptr,limit,output.ptr);
        check(cudaGetLastError(),"CUDA WoP kernel launch");
        check(cudaMemcpy(results.data(),output.ptr,n*sizeof(ProbeResult),cudaMemcpyDeviceToHost),
              "CUDA WoP kernel or download");

        int longest = 0;
        bool replay = false;
        for (int i=0; i<n; ++i) {
            const auto& result = results[i];
            if (result.count < 0 || !std::isfinite(result.payoff))
                throw std::runtime_error("CUDA probe walk failed or exceeded 10000 steps. Check mesh and epsilon.");
            if (result.count == 0) replay = true;
            longest = std::max(longest,result.count);
        }
        if (replay) {
            // Nothing in this batch has been collected. Restart at the same
            // global path ID so every completed trajectory contributes once.
            if (limit == maxLimit) throw std::runtime_error("CUDA probe exit limit exceeded");
            limit = std::min(2*limit,maxLimit);
            continue;
        }

        check(cudaMemcpy(batch.data(),entries.ptr,n*longest*sizeof(Exit),cudaMemcpyDeviceToHost),
              "CUDA WoP exit download");
        for (int i=0; i<n; ++i) {
            const auto& result = results[i];
            for (int j=0; j<result.count; ++j) path[j] = batch[j*n+i];
            collect(path.data(),result.count,result.payoff);
        }
        offset += n;
        if (longest < limit/2) limit = std::max(initialLimit,limit/2);
    }
}
} // namespace cuda_detail
} // namespace pde

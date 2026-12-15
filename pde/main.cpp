#include "Benchmarks.h"
#include "BVH.h"
#include "Solver.h"
#ifdef PDE_WITH_CUDA
#include "CudaWalks.h"
#endif
#include <algorithm>
#include <charconv>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <string>

namespace {
using namespace pde;
namespace fs = std::filesystem;

struct Config {
    fs::path mesh, out = "field";
    int size = 128;
    std::optional<double> slice;
    BoundaryKind kind = BoundaryKind::Harmonic;
    std::string backend = "auto";
    Options options;
};

void help() {
    std::cout << R"(PDESolver - Dirichlet problems on closed 3D triangle meshes
  --mesh FILE                 OBJ boundary (default: bundled Spot)
  --method wos|wop            Walk on Spheres or Walk on Probes (default: wop)
  --backend auto|cpu|cuda     Auto uses CUDA when available
  --case harmonic|poisson|constant
  --size N                    Resolution of square slice, 2 to 2048 (128)
  --slice X                   Object-space x coordinate (default: box midpoint)
  --walks N                   Walks per query (WoS) or probe (WoP), default 32
  --epsilon E                 Boundary tolerance in OBJ units (0.0005)
  --seed N                    Unsigned 64-bit seed (1)
  --out PREFIX                Write PREFIX.csv and PREFIX.bmp (field)
)";
}

template<typename T>
T integer(const std::string& s) {
    T n{};
    auto end = s.data()+s.size();
    auto parsed = std::from_chars(s.data(),end,n);
    if (parsed.ec != std::errc{} || parsed.ptr != end)
        throw std::invalid_argument("Expected an integer, got " + s);
    return n;
}

double real(const std::string& s) {
    size_t pos = 0;
    const double n = std::stod(s,&pos);
    if (pos != s.size() || !std::isfinite(n))
        throw std::invalid_argument("Expected a finite number, got " + s);
    return n;
}

Config parse(int argc,char** argv) {
    Config c;
    // Keep the default independent of the Visual Studio debugger's working directory.
    const fs::path spot = "meshes/spot_smooth.obj";
    c.mesh = fs::absolute(argv[0]).parent_path()/spot;
    if (!fs::is_regular_file(c.mesh)) c.mesh = spot;
    for (int i=1; i<argc; ++i) {
        const std::string key = argv[i];
        if (++i>=argc) throw std::invalid_argument("Missing value for " + key);
        const std::string value = argv[i];
        if (key=="--mesh") c.mesh=value;
        else if (key=="--out") c.out=value;
        else if (key=="--size") c.size=integer<int>(value);
        else if (key=="--walks") c.options.walks=integer<int>(value);
        else if (key=="--seed") c.options.seed=integer<std::uint64_t>(value);
        else if (key=="--slice") c.slice=real(value);
        else if (key=="--epsilon") c.options.epsilon=real(value);
        else if (key=="--backend") {
            if (value!="cpu" && value!="cuda" && value!="auto")
                throw std::invalid_argument("Choose auto, cpu or cuda");
            c.backend=value;
        } else if (key=="--method") {
            if (value=="wos") c.options.method=Method::Spheres;
            else if (value=="wop") c.options.method=Method::Probes;
            else throw std::invalid_argument("Choose wos or wop");
        } else if (key=="--case") {
            if (value=="harmonic") c.kind=BoundaryKind::Harmonic;
            else if (value=="poisson") c.kind=BoundaryKind::Poisson;
            else if (value=="constant") c.kind=BoundaryKind::Constant;
            else throw std::invalid_argument("Choose harmonic, poisson or constant");
        } else throw std::invalid_argument("Unknown option " + key);
    }
    if (c.size<2 || c.size>2048 || c.options.walks<1 || c.options.epsilon<=0 || c.out.empty())
        throw std::invalid_argument("Check --size, --walks, --epsilon and --out. See --help.");
    return c;
}

struct Slice {
    std::vector<Point> points;
    std::vector<int> pixels;
};

Slice makeSlice(const Config& c,const BVH& mesh,const AABB& box) {
    const Point lo(box.min), hi(box.max), center=(lo+hi)*0.5;
    const double x=c.slice.value_or(center.x);
    const double delta=1.05*std::max(hi.y-lo.y,hi.z-lo.z)/c.size;
    Slice slice;
    for (int row=0;row<c.size;++row) for (int col=0;col<c.size;++col) {
        Point p{x,center.y+(c.size/2.0-row-0.5)*delta,center.z+(c.size/2.0-col-0.5)*delta};
        if (!mesh.Contains(p)) continue;
        slice.points.push_back(p);
        slice.pixels.push_back(row*c.size+col);
    }
    if (slice.points.empty()) throw std::runtime_error("No interior pixels. Check --slice and --size.");
    return slice;
}

// A 24-bit bottom-up bitmap opens in Windows Photos without a plotting runtime.
void bitmap(const fs::path& path,int side,const Slice& slice,const Result& result) {
    const unsigned stride = (3*side+3)&~3u;
    std::vector<unsigned char> data(54+stride*side,0);
    auto put = [&](int off,unsigned x,int bytes=4) {
        for (int i=0;i<bytes;++i) data[off+i]=static_cast<unsigned char>(x>>(8*i));
    };
    data[0]='B'; data[1]='M'; put(2,static_cast<unsigned>(data.size())); put(10,54);
    put(14,40); put(18,side); put(22,side); put(26,1,2); put(28,24,2); put(34,stride*side);
    auto range = std::minmax_element(result.values.begin(),result.values.end());
    const double low=*range.first, high=*range.second;
    std::cout << "Field range [" << low << ", " << high << "]\n";
    const Point blue(39,63,133), teal(21,164,152), yellow(252,229,112);
    for (size_t i=0;i<slice.pixels.size();++i) {
        double t=high>low ? (result.values[i]-low)/(high-low) : 0.5;
        const Point rgb=t<0.5 ? glm::mix(blue,teal,2*t) : glm::mix(teal,yellow,2*t-1);
        const int pixel=slice.pixels[i];
        const unsigned pos=54+(side-1-pixel/side)*stride+3*(pixel%side);
        for (int k=0;k<3;++k) data[pos+k]=static_cast<unsigned char>(std::lround(rgb[2-k]));
    }
    std::ofstream out(path,std::ios::binary);
    out.write(reinterpret_cast<const char*>(data.data()),data.size());
    out.close();
    if (!out) throw std::runtime_error("Cannot write " + path.string());
}

void save(const Config& c,const Slice& slice,const Result& result,const Field& exact) {
    const bool paired = c.options.method==Method::Probes;
    if (!c.out.parent_path().empty()) fs::create_directories(c.out.parent_path());
    const auto csv=c.out.string()+".csv", bmp=c.out.string()+".bmp";
    std::ofstream out(csv);
    out << "col,row,x,y,z,exact,estimate,error" << (paired ? ",starts_only" : "") << '\n'
        << std::setprecision(17);
    double sum=0, baseline=0;
    for (size_t i=0;i<slice.points.size();++i) {
        const auto& p=slice.points[i];
        const double ref=exact(p), error=result.values.at(i)-ref;
        if (!std::isfinite(error)) throw std::runtime_error("Non-finite estimate");
        sum+=error*error;
        out << slice.pixels[i]%c.size << ',' << slice.pixels[i]/c.size << ','
            << p.x << ',' << p.y << ',' << p.z << ',' << ref << ',' << result.values[i] << ',' << error;
        if (paired) {
            const double e=result.startsOnly.at(i)-ref;
            baseline+=e*e;
            out << ',' << result.startsOnly[i];
        }
        out << '\n';
    }
    out.close();
    if (!out) throw std::runtime_error("Cannot write " + csv);
    if (paired) std::cout << "Starts-only RMSE " << std::sqrt(baseline/slice.points.size()) << '\n';
    std::cout << "RMSE " << std::sqrt(sum/slice.points.size()) << '\n';
    bitmap(bmp,c.size,slice,result);
    std::cout << "Wrote " << fs::absolute(csv) << " and " << fs::absolute(bmp) << '\n';
}
} // namespace

int main(int argc, char** argv) try {
    if (argc==2 && std::string(argv[1])=="--help") { help(); return 0; }
    const Config c=parse(argc,argv);
    bool gpu=false;
    if (c.backend!="cpu") {
        std::string reason="built without CUDA. Enable PDE_ENABLE_CUDA or use the vs2026-cuda preset";
#ifdef PDE_WITH_CUDA
        gpu=pde::cudaAvailable(reason);
#endif
        if (!gpu && c.backend=="cuda") throw std::runtime_error("CUDA unavailable, " + reason);
        if (!gpu) std::cout << "Using CPU (" << reason << ")\n";
    }
    // The domain owns a validated triangle hierarchy for all CPU and GPU paths.
    const BVH mesh = BVH::fromObj(c.mesh.string());
    const Slice slice=makeSlice(c,mesh,mesh.GetBounds());
    const Field field=[kind=c.kind](const Point& p){return benchmarkValue(kind,p.x,p.y,p.z);};
    std::cout << (gpu ? "CUDA " : "CPU ") << (c.options.method==Method::Spheres ? "WoS" : "WoP")
              << " | " << slice.points.size() << " queries | " << c.options.walks
              << " walks per " << (c.options.method==Method::Spheres ? "query" : "probe")
              << " | seed " << c.options.seed << std::endl;
    const auto start=std::chrono::steady_clock::now();
    Result result;
#ifdef PDE_WITH_CUDA
    if (gpu) result=solveCuda(mesh,slice.points,c.options,c.kind);
    else
#endif
        result=solve(mesh,{field,benchmarkSource(c.kind)},slice.points,c.options);
    const auto seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    std::cout << "Solve time " << seconds << " s | " << result.paths << " paths";
    if (result.probes) std::cout << " | " << result.probes << " probes | " << result.reused << " reused exits";
    std::cout << '\n';
    save(c,slice,result,field);
    return 0;
} catch (const std::exception& e) {
    std::cerr << "PDESolver: " << e.what() << '\n';
    return 1;
}

#include "PDESolver.h"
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

namespace
{
// Each example gives both boundary data for the walks and an interior
// reference for measuring error. Only the CLI evaluates the latter.
enum BoundaryKind
{
	HARMONIC,
	POISSON,
	CONSTANT
};

double GetSource(BoundaryKind kind)
{
	return kind == POISSON ? 3.0 : 0.0;
}

double GetExactValue(BoundaryKind kind, const Vector3d& p)
{
	if (kind == CONSTANT)
		return 1.0;
	// Delta(|p|^2) = 6 in three dimensions.
	return 0.45 + 0.32 * p.z + 0.25 * (p.y * p.y - p.x * p.x) - GetSource(kind) * glm::dot(p, p) / 6.0;
}

namespace fs = std::filesystem;

struct Config
{
	fs::path mesh, out = "field";
	int size = 128;
	std::optional<double> slice;
	BoundaryKind kind = HARMONIC;
	PDESolver::Options options;
};

void PrintHelp()
{
	std::cout << R"(PDESolver - Dirichlet problems on closed 3D triangle meshes
  --mesh FILE                 OBJ boundary (default: bundled Spot)
  --method wos|wop            Walk on Spheres or Walk on Probes (default: wop)
  --case harmonic|poisson|constant
  --size N                    Resolution of square slice, 2 to 2048 (128)
  --slice X                   Object-space x coordinate (default: box midpoint)
  --walks N                   Walks per query (WoS) or probe (WoP), default 32
  --epsilon E                 Boundary tolerance in OBJ units (0.0005)
  --seed N                    Unsigned 64-bit seed (1)
  --out PREFIX                Write PREFIX.csv and PREFIX.bmp (field)
)";
}

template <typename T> T ParseInteger(const std::string& s)
{
	T n{};
	auto end = s.data() + s.size();
	auto parsed = std::from_chars(s.data(), end, n);
	if (parsed.ec != std::errc{} || parsed.ptr != end)
		throw std::invalid_argument("Expected an integer, got " + s);
	return n;
}

double ParseReal(const std::string& s)
{
	size_t pos = 0;
	const double n = std::stod(s, &pos);
	if (pos != s.size() || !std::isfinite(n))
		throw std::invalid_argument("Expected a finite number, got " + s);
	return n;
}

Config ParseOptions(int argc, char** argv)
{
	Config c;
	// Keep the default independent of the Visual Studio debugger's working directory.
	const fs::path spot = "scenes/mesh/spot_smooth.obj";
	c.mesh = fs::absolute(argv[0]).parent_path() / spot;
	if (!fs::is_regular_file(c.mesh))
		c.mesh = spot;
	for (int i = 1; i < argc; ++i)
	{
		const std::string key = argv[i];
		if (++i >= argc)
			throw std::invalid_argument("Missing value for " + key);
		const std::string value = argv[i];
		if (key == "--mesh")
			c.mesh = value;
		else if (key == "--out")
			c.out = value;
		else if (key == "--size")
			c.size = ParseInteger<int>(value);
		else if (key == "--walks")
			c.options.walks = ParseInteger<int>(value);
		else if (key == "--seed")
			c.options.seed = ParseInteger<std::uint64_t>(value);
		else if (key == "--slice")
			c.slice = ParseReal(value);
		else if (key == "--epsilon")
			c.options.epsilon = ParseReal(value);
		else if (key == "--method")
		{
			if (value == "wos")
				c.options.method = PDESolver::WALK_ON_SPHERES;
			else if (value == "wop")
				c.options.method = PDESolver::WALK_ON_PROBES;
			else
				throw std::invalid_argument("Choose wos or wop");
		}
		else if (key == "--case")
		{
			if (value == "harmonic")
				c.kind = HARMONIC;
			else if (value == "poisson")
				c.kind = POISSON;
			else if (value == "constant")
				c.kind = CONSTANT;
			else
				throw std::invalid_argument("Choose harmonic, poisson or constant");
		}
		else
			throw std::invalid_argument("Unknown option " + key);
	}
	if (c.size < 2 || c.size > 2048 || c.options.walks < 1 || c.options.epsilon <= 0 || c.out.empty())
		throw std::invalid_argument("Check --size, --walks, --epsilon and --out. See --help.");
	return c;
}

// Store only interior pixels. Each walk can leave the slice and explore the full volume.
struct Slice
{
	std::vector<Vector3d> points;
	std::vector<int> pixels;
};

Slice MakeSlice(const Config& c, const BVH& mesh, const AABB& box)
{
	const Vector3d lo(box.min), hi(box.max), center = (lo + hi) * 0.5;
	const double x = c.slice.value_or(center.x);
	const double delta = 1.05 * std::max(hi.y - lo.y, hi.z - lo.z) / c.size;
	Slice slice;
	for (int row = 0; row < c.size; ++row)
		for (int col = 0; col < c.size; ++col)
		{
			Vector3d p{x, center.y + (c.size / 2.0 - row - 0.5) * delta,
			           center.z + (c.size / 2.0 - col - 0.5) * delta};
			if (!mesh.Contains(p))
				continue;
			slice.points.push_back(p);
			slice.pixels.push_back(row * c.size + col);
		}
	if (slice.points.empty())
		throw std::runtime_error("No interior pixels. Check --slice and --size.");
	return slice;
}

// A 24-bit bottom-up bitmap opens in Windows Photos without a plotting runtime.
void SaveBitmap(const fs::path& path, int side, const Slice& slice, const PDESolver::Result& result)
{
	const unsigned stride = (3 * side + 3) & ~3u;
	std::vector<unsigned char> data(54 + stride * side, 0);
	auto put = [&](int off, unsigned x, int bytes = 4) {
		for (int i = 0; i < bytes; ++i)
			data[off + i] = static_cast<unsigned char>(x >> (8 * i));
	};
	data[0] = 'B';
	data[1] = 'M';
	put(2, static_cast<unsigned>(data.size()));
	put(10, 54);
	put(14, 40);
	put(18, side);
	put(22, side);
	put(26, 1, 2);
	put(28, 24, 2);
	put(34, stride * side);
	auto range = std::minmax_element(result.values.begin(), result.values.end());
	const double low = *range.first, high = *range.second;
	std::cout << "Field range [" << low << ", " << high << "]\n";
	const Vector3d blue(39, 63, 133), teal(21, 164, 152), yellow(252, 229, 112);
	for (size_t i = 0; i < slice.pixels.size(); ++i)
	{
		double t = high > low ? (result.values[i] - low) / (high - low) : 0.5;
		const Vector3d rgb = t < 0.5 ? glm::mix(blue, teal, 2 * t) : glm::mix(teal, yellow, 2 * t - 1);
		const int pixel = slice.pixels[i];
		const unsigned pos = 54 + (side - 1 - pixel / side) * stride + 3 * (pixel % side);
		for (int k = 0; k < 3; ++k)
			data[pos + k] = static_cast<unsigned char>(std::lround(rgb[2 - k]));
	}
	std::ofstream out(path, std::ios::binary);
	out.write(reinterpret_cast<const char*>(data.data()), data.size());
	out.close();
	if (!out)
		throw std::runtime_error("Cannot write " + path.string());
}

void SaveResults(const Config& c, const Slice& slice, const PDESolver::Result& result)
{
	const bool paired = c.options.method == PDESolver::WALK_ON_PROBES;
	if (!c.out.parent_path().empty())
		fs::create_directories(c.out.parent_path());
	const auto csv = c.out.string() + ".csv", bmp = c.out.string() + ".bmp";
	std::ofstream out(csv);
	out << "col,row,x,y,z,exact,estimate,error" << (paired ? ",starts_only" : "") << '\n' << std::setprecision(17);
	double sum = 0, baseline = 0;
	for (size_t i = 0; i < slice.points.size(); ++i)
	{
		const auto& p = slice.points[i];
		const double ref = GetExactValue(c.kind, p), error = result.values.at(i) - ref;
		if (!std::isfinite(error))
			throw std::runtime_error("Non-finite estimate");
		sum += error * error;
		out << slice.pixels[i] % c.size << ',' << slice.pixels[i] / c.size << ',' << p.x << ',' << p.y << ','
		    << p.z << ',' << ref << ',' << result.values[i] << ',' << error;
		if (paired)
		{
			const double e = result.startsOnly.at(i) - ref;
			baseline += e * e;
			out << ',' << result.startsOnly[i];
		}
		out << '\n';
	}
	out.close();
	if (!out)
		throw std::runtime_error("Cannot write " + csv);
	if (paired)
		std::cout << "Starts-only RMSE " << std::sqrt(baseline / slice.points.size()) << '\n';
	std::cout << "RMSE " << std::sqrt(sum / slice.points.size()) << '\n';
	SaveBitmap(bmp, c.size, slice, result);
	std::cout << "Wrote " << fs::absolute(csv) << " and " << fs::absolute(bmp) << '\n';
}
} // namespace

int main(int argc, char** argv)
try
{
	if (argc == 2 && std::string(argv[1]) == "--help")
	{
		PrintHelp();
		return 0;
	}
	const Config c = ParseOptions(argc, argv);
	// Use the same identity transform and mesh loader as an untransformed
	// renderer object. Only the PDE entry point requires a watertight mesh.
	SceneObject boundary(Vector3f(0), Vector3f(0), 1.0f);
	boundary.CreatePrimitivesFromMesh(c.mesh.string(), true);
	const PDESolver solver(boundary);
	const BVH& mesh = solver.GetBVH();
	const Slice slice = MakeSlice(c, mesh, mesh.GetBounds());
	const auto field = [kind = c.kind](const Vector3d& p) { return GetExactValue(kind, p); };
	std::cout << "CPU " << (c.options.method == PDESolver::WALK_ON_SPHERES ? "WoS" : "WoP") << " | "
	          << slice.points.size() << " queries | " << c.options.walks << " walks per "
	          << (c.options.method == PDESolver::WALK_ON_SPHERES ? "query" : "probe") << " | seed "
	          << c.options.seed << std::endl;
	const auto start = std::chrono::steady_clock::now();
	const auto result = solver.Solve({field, GetSource(c.kind)}, slice.points, c.options);
	const auto seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
	std::cout << "Solve time " << seconds << " s | " << result.paths << " paths";
	if (result.probes)
		std::cout << " | " << result.probes << " probes | " << result.reused << " reused exits";
	std::cout << '\n';
	SaveResults(c, slice, result);
	return 0;
}
catch (const std::exception& e)
{
	std::cerr << "PDESolver: " << e.what() << '\n';
	return 1;
}

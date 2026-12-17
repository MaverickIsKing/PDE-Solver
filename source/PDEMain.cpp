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
#include <sstream>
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
	fs::path meshDirectory, mesh, out = "field";
	int size = 128;
	std::optional<double> slice;
	BoundaryKind kind = HARMONIC;
	PDESolver::Options options;
};

void PrintHelp()
{
	std::cout << R"(PDESolver - Dirichlet problems on closed 3D triangle meshes

Launch PDESolver without arguments for guided setup. Press Enter at each
prompt to accept the value in brackets, or type Q to quit.

For scripted runs:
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
	if (parsed.ec == std::errc::result_out_of_range)
		throw std::invalid_argument("That number is outside the supported range.");
	if (parsed.ec != std::errc{} || parsed.ptr != end)
		throw std::invalid_argument("Enter a whole number.");
	return n;
}

double ParseReal(const std::string& s)
{
	size_t pos = 0;
	double n;
	try
	{
		n = std::stod(s, &pos);
	}
	catch (const std::logic_error&)
	{
		throw std::invalid_argument("Enter a finite number.");
	}
	if (pos != s.size() || !std::isfinite(n))
		throw std::invalid_argument("Enter a finite number.");
	return n;
}

// Both input modes validate each setting before changing the current value.
void SetOption(Config& c, const std::string& key, const std::string& value)
{
	if (key == "--mesh")
	{
		fs::path file = value;
		if (value == "1" || value == "spot" || value == "Spot")
			file = c.meshDirectory / "spot_smooth.obj";
		else if (value == "2" || value == "cube" || value == "Cube")
			file = c.meshDirectory / "cube.obj";
		if (!fs::is_regular_file(file))
			throw std::invalid_argument("Cannot find mesh file " + file.string());
		c.mesh = file;
	}
	else if (key == "--out")
	{
		const fs::path prefix = value;
		if (!prefix.has_filename() || prefix.filename() == "." || prefix.filename() == "..")
			throw std::invalid_argument("Include a filename after the folder.");
		c.out = prefix;
	}
	else if (key == "--size")
	{
		const int size = ParseInteger<int>(value);
		if (size < 2 || size > 2048)
			throw std::invalid_argument("Enter an image size from 2 to 2048.");
		c.size = size;
	}
	else if (key == "--walks")
	{
		const int walks = ParseInteger<int>(value);
		if (walks < 1)
			throw std::invalid_argument("Enter at least one walk.");
		c.options.walks = walks;
	}
	else if (key == "--seed")
	{
		if (!value.empty() && value.front() == '-')
			throw std::invalid_argument("Enter a nonnegative integer for the seed.");
		c.options.seed = ParseInteger<std::uint64_t>(value);
	}
	else if (key == "--slice")
	{
		if (value == "m" || value == "M" || value == "midpoint")
			c.slice.reset();
		else
			c.slice = ParseReal(value);
	}
	else if (key == "--epsilon")
	{
		const double epsilon = ParseReal(value);
		if (epsilon <= 0)
			throw std::invalid_argument("Enter a tolerance greater than zero.");
		c.options.epsilon = epsilon;
	}
	else if (key == "--method")
	{
		if (value == "1" || value == "wop" || value == "WoP")
			c.options.method = PDESolver::WALK_ON_PROBES;
		else if (value == "2" || value == "wos" || value == "WoS")
			c.options.method = PDESolver::WALK_ON_SPHERES;
		else
			throw std::invalid_argument("Choose 1 (wop) or 2 (wos).");
	}
	else if (key == "--case")
	{
		if (value == "1" || value == "harmonic" || value == "Harmonic")
			c.kind = HARMONIC;
		else if (value == "2" || value == "poisson" || value == "Poisson")
			c.kind = POISSON;
		else if (value == "3" || value == "constant" || value == "Constant")
			c.kind = CONSTANT;
		else
			throw std::invalid_argument("Choose 1 (harmonic), 2 (poisson) or 3 (constant).");
	}
	else
		throw std::invalid_argument("Unknown option " + key);
}

// Read whole lines so paths can contain spaces and an empty line can select
// the displayed value. A closed input stream must never start a solve.
bool ReadAnswer(std::string& answer)
{
	if (!std::getline(std::cin, answer))
		return false;
	const auto first = answer.find_first_not_of(" \t\r");
	if (first == std::string::npos)
		answer.clear();
	else
		answer = answer.substr(first, answer.find_last_not_of(" \t\r") - first + 1);
	return answer != "q" && answer != "Q";
}

template <typename T>
bool Ask(Config& c, const char* key, const char* label, const T& current, const std::string& guide)
{
	std::cout << '\n' << guide << '\n';
	for (;;)
	{
		std::cout << label << " [" << current << "] > " << std::flush;
		std::string answer;
		if (!ReadAnswer(answer))
			return false;
		if (answer.empty())
			return true;
		// Windows "Copy as path" includes the surrounding quotes.
		if (answer.size() >= 2 && answer.front() == '"' && answer.back() == '"')
			answer = answer.substr(1, answer.size() - 2);
		try
		{
			SetOption(c, key, answer);
			return true;
		}
		catch (const std::exception& error)
		{
			std::cout << error.what() << '\n';
		}
	}
}

// Q or end of input cancels the session, even during an overwrite check.
std::optional<bool> AskYesNo(const char* question)
{
	for (;;)
	{
		std::cout << question << " [y/N] > " << std::flush;
		std::string answer;
		if (!ReadAnswer(answer))
			return std::nullopt;
		if (answer.empty() || answer == "n" || answer == "N" || answer == "no")
			return false;
		if (answer == "y" || answer == "Y" || answer == "yes")
			return true;
		std::cout << "Enter Y or N.\n";
	}
}

bool AskMesh(Config& c)
{
	const auto oldMesh = c.mesh;
	std::string current = c.mesh.string();
	if (c.mesh == c.meshDirectory / "spot_smooth.obj")
		current = "1 Spot";
	else if (c.mesh == c.meshDirectory / "cube.obj")
		current = "2 Cube";
	if (!Ask(c, "--mesh", "Mesh", current,
	         "Choose a closed surface or paste the path to your own OBJ file.\n"
	         "1  Spot (curved mesh)    2  Cube (simple test)"))
		return false;
	// A slice from the last mesh might lie outside the new one.
	if (c.mesh != oldMesh)
		c.slice.reset();
	return true;
}

bool OutputExists(const fs::path& prefix)
{
	return fs::exists(prefix.string() + ".csv") || fs::exists(prefix.string() + ".bmp");
}

bool AskSettings(Config& c, const AABB& box)
{
	if (!Ask(c, "--method", "Method", c.options.method == PDESolver::WALK_ON_PROBES ? "1 WoP" : "2 WoS",
	         "1  Walk on Probes (WoP) shares samples across points.\n"
	         "2  Walk on Spheres (WoS) starts independent walks at each point."))
		return false;
	const char* problems[] = {"1 Harmonic", "2 Poisson", "3 Constant"};
	if (!Ask(c, "--case", "Problem", problems[c.kind],
	         "1  Harmonic solves Laplace's equation with no internal source.\n"
	         "2  Poisson adds a uniform source of 3.\n"
	         "3  Constant checks that the solution stays at 1 everywhere."))
		return false;
	if (!Ask(c, "--size", "Image size", c.size,
	         "Square image width in pixels (2 to 2048). Larger images take longer."))
		return false;

	const double middle = (double(box.min.x) + box.max.x) * 0.5;
	std::ostringstream guide;
	guide << "Cut a YZ slice through the mesh. Enter X between " << box.min.x << " and " << box.max.x
	      << "\nor M for the midpoint (" << middle << ").";
	const auto previousSlice = c.slice;
	for (;;)
	{
		if (!Ask(c, "--slice", "Slice X", c.slice.value_or(middle), guide.str()))
			return false;
		if (!c.slice || (*c.slice > box.min.x && *c.slice < box.max.x))
			break;
		std::cout << "The slice must be inside the mesh bounds.\n";
		c.slice = previousSlice;
	}

	const bool probes = c.options.method == PDESolver::WALK_ON_PROBES;
	if (!Ask(c, "--walks", probes ? "Walks per probe" : "Walks per point", c.options.walks,
	         "Choose at least 1 path. More walks usually reduce noise but take longer."))
		return false;
	if (!Ask(c, "--epsilon", "Boundary tolerance (epsilon)", c.options.epsilon,
	         "Stop this close to the surface in mesh units. Use a positive number.\n"
	         "Smaller values usually reduce boundary error and require more steps."))
		return false;
	if (!Ask(c, "--seed", "Seed", c.options.seed,
	         "Use a nonnegative integer. Keep the seed to repeat a run or change it for new paths."))
		return false;
	while (Ask(c, "--out", "Output prefix", c.out.string(),
	           "Enter a name without an extension. For example, results/spot creates\n"
	           "results/spot.bmp (field image) and results/spot.csv (samples and errors)."))
	{
		if (!OutputExists(c.out))
			return true;
		const auto overwrite = AskYesNo("Output already exists. Replace it? Enter N to pick another name.");
		if (!overwrite.has_value())
			return false;
		if (*overwrite)
			return true;
		// After declining, Enter should always offer a safe way forward.
		const auto prefix = c.out.string();
		for (size_t i = 1; OutputExists(c.out); ++i)
			c.out = prefix + "_" + std::to_string(i);
	}
	return false;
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
		throw std::runtime_error("No interior pixels. Try another slice X or a larger image size.");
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
	std::cout << "Samples  " << fs::absolute(csv).string() << '\n'
	          << "Image    " << fs::absolute(bmp).string() << '\n';
}

// Load the boundary first so the interactive slice prompt can show this mesh's X range.
bool RunSolver(Config& c, bool interactive)
{
	// Use the same identity transform and mesh loader as an untransformed
	// renderer object. Only the PDE entry point requires a watertight mesh.
	SceneObject boundary(Vector3f(0), Vector3f(0), 1.0f);
	boundary.CreatePrimitivesFromMesh(c.mesh.string(), true);
	const PDESolver solver(boundary);
	const BVH& mesh = solver.GetBVH();
	if (interactive && !AskSettings(c, mesh.GetBounds()))
		return false;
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
	return true;
}
} // namespace

int main(int argc, char** argv)
try
{
	Config c;
	const fs::path meshes = "scenes/mesh";
	c.meshDirectory = fs::absolute(argv[0]).parent_path() / meshes;
	if (!fs::is_regular_file(c.meshDirectory / "spot_smooth.obj"))
		c.meshDirectory = meshes;
	c.mesh = c.meshDirectory / "spot_smooth.obj";

	if (argc > 1)
	{
		if (argc == 2 && std::string(argv[1]) == "--help")
		{
			PrintHelp();
			return 0;
		}
		for (int i = 1; i < argc; i += 2)
		{
			if (i + 1 == argc)
				throw std::invalid_argument(std::string("Missing value for ") + argv[i]);
			SetOption(c, argv[i], argv[i + 1]);
		}
		RunSolver(c, false);
		return 0;
	}

	std::cout << "PDESolver | CPU\n"
	          << "Press Enter to accept the setting in brackets. Type Q at any prompt to quit.\n"
	          << "Working directory: " << fs::current_path().string() << '\n';
	for (;;)
	{
		// Only a successful solve should replace the previous defaults.
		Config next = c;
		if (!AskMesh(next))
			break;
		try
		{
			if (!RunSolver(next, true))
				break;
			c = next;
		}
		catch (const std::exception& error)
		{
			std::cout << "Could not complete the solve. " << error.what() << '\n';
			continue;
		}
		if (!AskYesNo("\nSet up another solve with these values as defaults?").value_or(false))
			break;
	}
	return 0;
}
catch (const std::exception& e)
{
	std::cerr << "PDESolver: " << e.what() << '\n';
	return 1;
}

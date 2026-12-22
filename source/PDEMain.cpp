#include "PDEImage.h"
#include "Scene.h"
#include <algorithm>
#include <charconv>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>

namespace
{
enum ProblemKind
{
	HARMONIC,
	POISSON,
	CONSTANT,
	SCREENED,
	ADVECTION,
	ANISOTROPIC,
	HEAT
};

const char* const problems[] = {"1 Harmonic", "2 Poisson", "3 Constant", "4 Screened Poisson",
                                "5 Advection-diffusion", "6 Anisotropic diffusion", "7 Heat equation"};

namespace fs = std::filesystem;

const unsigned numThreads = std::max(1u, std::thread::hardware_concurrency());

struct Config
{
	unsigned workers = numThreads;
	fs::path meshDirectory, mesh, out = "field";
	bool saveFiles = true; // Scripted runs keep their existing exports. Ask on each interactive run.
	int size = 128;
	std::optional<double> slice;
	ProblemKind kind = HARMONIC;
	double absorption = 4.0, drift = 2.0, diffusion = 4.0;
	PDESolver::Options options;
	int heatSize = 80;
	PDESolver::HeatOptions heat;

	// Keep the last steady method and heat method independently.
	PDESolver::Options& Sampling() { return kind == HEAT ? heat.sampling : options; }
};

// Each example supplies exact boundary values. Only the CLI evaluates that
// function at interior points to measure the error after the walks finish.
PDESolver::Problem GetProblem(const Config& c, const AABB& box)
{
	// Normalize the new examples by the longest half-extent, so their
	// controls have the same meaning for OBJ files in different units.
	const Vector3d half = (Vector3d(box.max) - Vector3d(box.min)) * 0.5;
	const Vector3d center = Vector3d(box.min) + half;
	const double length = std::max({half.x, half.y, half.z});
	PDESolver::Problem problem;
	if (c.kind == SCREENED)
	{
		// Both exponentials solve the homogeneous screened equation.
		problem.absorption = c.absorption / (length * length);
		problem.source = 0.2 * problem.absorption;
		problem.boundary = [center, length, k = std::sqrt(c.absorption)](const Vector3d& p) {
			const Vector3d q = (p - center) / length;
			return 0.2 + 0.4 * (std::exp(k * (q.z - 1)) + std::exp(-k * (q.y + 1)));
		};
	}
	else if (c.kind == ADVECTION)
	{
		// The second Y derivative balances drift times the first Z derivative.
		problem.drift.z = c.drift / length;
		problem.boundary = [center, length, drift = c.drift](const Vector3d& p) {
			const Vector3d q = (p - center) / length;
			return 0.5 + 0.25 * q.z + 0.125 * drift * q.y * q.y;
		};
	}
	else if (c.kind == ANISOTROPIC)
	{
		// D_y * u_yy + u_zz = 0, even when diffusion along Y differs.
		problem.diffusion.y = c.diffusion;
		problem.boundary = [center, length, d = c.diffusion](const Vector3d& p) {
			const Vector3d q = (p - center) / length;
			return 0.45 + 0.25 * q.z + 0.45 * (q.y * q.y - d * q.z * q.z) / std::max(d, 1.0);
		};
	}
	else if (c.kind == CONSTANT)
		problem.boundary = [](const Vector3d&) { return 1.0; };
	else
	{
		problem.source = c.kind == POISSON ? 3.0 : 0.0;
		problem.boundary = [source = problem.source](const Vector3d& p) {
			// Delta(|p|^2) = 6 in three dimensions.
			return 0.45 + 0.32 * p.z + 0.25 * (p.y * p.y - p.x * p.x) - source * glm::dot(p, p) / 6.0;
		};
	}
	return problem;
}

void PrintHelp()
{
	std::cout << R"(PDESolver - Dirichlet problems on closed 3D triangle meshes

Launch PDESolver without arguments for guided setup. Press Enter at each
prompt to accept the value in brackets, or type Q to quit.
Enter skips saving at the interactive save prompt. MiniFB still displays
the field in a terminal when enabled. Press Esc to return.
Scripted runs and redirected input skip the window.

For scripted runs:
  --mesh FILE                 OBJ boundary (default: bundled Spot)
  --method wos|wop            Walk on Spheres or Walk on Probes. Steady wop, heat wos
  --case harmonic|poisson|constant|screened|advection|anisotropic|heat
  --absorption A              Screened Poisson strength, positive (4)
  --drift B                   Advection along Z, signed Peclet number (2)
  --diffusion D               Anisotropic Y/X diffusivity ratio, positive (4)
  --size N                    Slice width in pixels. Steady 2 to 2048 (128), heat 8 to 160 (80)
  --diffusivity D             Heat diffusivity in normalized coordinates (0.1)
  --duration T                Heat simulation end time, positive (0.2)
  --frames N                  Heat snapshots including both endpoints, 2 to 241 (61)
  --slice X                   Object-space x coordinate (default: box midpoint)
  --walks N                   Paths per query (WoS) or probe (WoP). Steady 32, heat 128
  --epsilon E                 Boundary tolerance in OBJ units (0.0005)
  --seed N                    Unsigned 64-bit seed (1)
  --threads N                 CPU threads, from 1 to the hardware thread count (default: all)
  --save yes|no               Save both files, final frame for heat (yes for scripted runs)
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

bool ParseYesNo(const std::string& answer)
{
	if (answer == "n" || answer == "N" || answer == "no")
		return false;
	if (answer == "y" || answer == "Y" || answer == "yes")
		return true;
	throw std::invalid_argument("Enter Y or N.");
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
	else if (key == "--save")
		c.saveFiles = ParseYesNo(value);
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
		if (c.kind == HEAT)
		{
			if (size < 8 || size > 160)
				throw std::invalid_argument("Enter a heat image size from 8 to 160.");
			c.heatSize = size;
			return;
		}
		if (size < 2 || size > 2048)
			throw std::invalid_argument("Enter an image size from 2 to 2048.");
		c.size = size;
	}
	else if (key == "--frames")
	{
		const int frames = ParseInteger<int>(value);
		if (frames < 2 || frames > 241)
			throw std::invalid_argument("Enter a frame count from 2 to 241.");
		c.heat.frames = frames;
	}
	else if (key == "--duration" || key == "--diffusivity")
	{
		const double number = ParseReal(value);
		if (number <= 0)
			throw std::invalid_argument("Enter a positive value.");
		if (key == "--duration")
			c.heat.duration = number;
		else
			c.heat.diffusivity = number;
	}
	else if (key == "--walks")
	{
		const int walks = ParseInteger<int>(value);
		if (walks < 1)
			throw std::invalid_argument("Enter at least one walk.");
		c.Sampling().walks = walks;
	}
	else if (key == "--threads")
	{
		const unsigned workers = ParseInteger<unsigned>(value);
		if (!workers || workers > numThreads)
			throw std::invalid_argument("Choose 1 to " + std::to_string(numThreads) + " CPU threads.");
		c.workers = workers;
	}
	else if (key == "--seed")
	{
		if (!value.empty() && value.front() == '-')
			throw std::invalid_argument("Enter a nonnegative integer for the seed.");
		c.Sampling().seed = ParseInteger<std::uint64_t>(value);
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
		c.Sampling().epsilon = epsilon;
	}
	else if (key == "--method")
	{
		if (value == "1" || value == "wop" || value == "WoP")
			c.Sampling().method = PDESolver::WALK_ON_PROBES;
		else if (value == "2" || value == "wos" || value == "WoS")
			c.Sampling().method = PDESolver::WALK_ON_SPHERES;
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
		else if (value == "4" || value == "screened" || value == "Screened")
			c.kind = SCREENED;
		else if (value == "5" || value == "advection" || value == "Advection")
			c.kind = ADVECTION;
		else if (value == "6" || value == "anisotropic" || value == "Anisotropic")
			c.kind = ANISOTROPIC;
		else if (value == "7" || value == "heat" || value == "Heat")
			c.kind = HEAT;
		else
			throw std::invalid_argument("Choose a problem from 1 to 7.");
	}
	else if (key == "--absorption")
	{
		const double strength = ParseReal(value);
		if (strength <= 0)
			throw std::invalid_argument("Absorption must be greater than zero.");
		c.absorption = strength;
	}
	else if (key == "--drift")
		c.drift = ParseReal(value);
	else if (key == "--diffusion")
	{
		const double ratio = ParseReal(value);
		if (ratio <= 0)
			throw std::invalid_argument("The diffusion ratio must be greater than zero.");
		c.diffusion = ratio;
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
		try
		{
			return answer.empty() ? false : ParseYesNo(answer);
		}
		catch (const std::invalid_argument& error)
		{
			std::cout << error.what() << '\n';
		}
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
	if (!Ask(c, "--case", "Problem", problems[c.kind],
	         "1  Harmonic solves Laplace's equation with no internal source.\n"
	         "2  Poisson adds a uniform source of 3.\n"
	         "3  Constant checks that the solution stays at 1 everywhere.\n"
	         "4  Screened Poisson pulls the field toward an equilibrium of 0.2.\n"
	         "5  Advection-diffusion transports the field along the Z axis.\n"
	         "6  Anisotropic diffusion changes how fast the field spreads along Y.\n"
	         "7  Heat equation follows a hot spot as it diffuses over time."))
		return false;
	if (!Ask(c, "--method", "Method", c.Sampling().method == PDESolver::WALK_ON_PROBES ? "1 WoP" : "2 WoS",
	         "1  Walk on Probes (WoP) shares samples across points.\n"
	         "2  Walk on Spheres (WoS) starts independent walks at each point."))
		return false;
	if (c.kind == SCREENED && !Ask(c, "--absorption", "Absorption strength", c.absorption,
	         "Use a positive number. Higher values shorten the reach of boundary data."))
		return false;
	if (c.kind == ADVECTION && !Ask(c, "--drift", "Z drift (Peclet number)", c.drift,
	         "Positive values transport toward +Z, negative toward -Z. Zero stops transport.\n"
	         "Start between -3 and 3. Strong drift can require many more walks."))
		return false;
	if (c.kind == ANISOTROPIC && !Ask(c, "--diffusion", "Y diffusion ratio", c.diffusion,
	         "Use a positive ratio. 1 spreads equally in all directions.\n"
	         "4 gives four times the diffusivity along Y as along X and Z."))
		return false;
	if (c.kind == HEAT)
	{
		std::cout << (c.Sampling().method == PDESolver::WALK_ON_PROBES ?
		              "\nHeat WoP shares probe exits across points and tracks each point's travel time.\n" :
		              "\nHeat WoS traces separate paths per point and reuses them across frames.\n");
		if (!Ask(c, "--diffusivity", "Thermal diffusivity", c.heat.diffusivity,
		         "Positive diffusivity in normalized mesh units. Larger values spread heat faster."))
			return false;
		if (!Ask(c, "--duration", "End time", c.heat.duration,
		         "Simulate from time zero to this positive time. Longer runs let the hot spot cool further."))
			return false;
		if (!Ask(c, "--frames", "Frames", c.heat.frames,
		         "Choose 2 to 241 snapshots including the start and end. More frames smooth the animation."))
			return false;
		if (!Ask(c, "--size", "Heat image size", c.heatSize,
		         "Choose 8 to 160 pixels per side. A larger slice starts walks at more points."))
			return false;
	}
	else if (!Ask(c, "--size", "Image size", c.size,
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

	const auto& sampling = c.Sampling();
	const bool probes = sampling.method == PDESolver::WALK_ON_PROBES;
	if (!Ask(c, "--walks", probes ? "Walks per probe" : "Walks per point", sampling.walks,
	         "Choose at least 1 path. More walks usually reduce noise but take longer."))
		return false;
	if (!Ask(c, "--epsilon", "Boundary tolerance (epsilon)", sampling.epsilon,
	         "Stop this close to the surface in mesh units. Use a positive number.\n"
	         "Smaller values usually reduce boundary error and require more steps."))
		return false;
	if (!Ask(c, "--seed", "Seed", sampling.seed,
	         "Use a nonnegative integer. Keep the seed to repeat a run or change it for new paths."))
		return false;
	if (!Ask(c, "--threads", "CPU threads", c.workers,
	         "Use 1 to run serially or up to " + std::to_string(numThreads) + " to run walks in parallel."))
		return false;
	// Saving is opt-in for each solve, even when reusing the last settings.
	const auto save = AskYesNo(c.kind == HEAT ?
	    "\nSave the final heat frame as BMP and CSV? Press Enter to skip saving." :
	    "\nSave the BMP image and CSV samples? Press Enter to skip saving.");
	if (!save.has_value())
		return false;
	c.saveFiles = *save;
	if (!c.saveFiles)
		return true;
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

// The comparison frames borrow both the slice and the numerical results.
void Present(const Config& c, bool interactive, const std::vector<PDEImage>& frames)
{
	frames.back().PrintStats();
	if (c.saveFiles)
		frames.back().Save(c.out);
	else
		std::cout << "No files saved.\n";
#ifdef PDE_WITH_MINIFB
	if (interactive)
	{
		const auto method = c.kind == HEAT ? c.heat.sampling.method : c.options.method;
		PDEImage::Show(std::string(problems[c.kind]) + (method == PDESolver::WALK_ON_PROBES ? " WoP" : " WoS"), frames);
	}
#else
	(void)interactive;
#endif
}

void RunHeat(const Config& c, const PDESolver& solver, const PDESlice& slice, bool interactive)
{
	// Start at the slice point furthest from the boundary. This keeps the
	// heat source inside concave meshes even if the box center lies outside.
	Vector3d center = slice.points.front(), nearest;
	double best = -1;
	for (const auto& p : slice.points)
	{
		const double distance = solver.GetBVH().ClosestPoint(p, nearest);
		if (distance > best)
		{
			center = p;
			best = distance;
		}
	}
	const auto bounds = solver.GetBVH().GetBounds();
	const Vector3d extent = Vector3d(bounds.max) - Vector3d(bounds.min);
	const double length = 0.5 * std::max({extent.x, extent.y, extent.z});
	auto options = c.heat;
	options.diffusivity *= length * length;
	options.workers = c.workers;

	// The walk sees the Gaussian at t = 0 and on the mesh boundary.
	// Evaluate the interior reference at positive times only after solving.
	const double variance = 0.15 * 0.15 * length * length;
	const auto exact = [center, variance, alpha = options.diffusivity](const Vector3d& p, double t) {
		const double spread = variance + 2 * alpha * t;
		const double ratio = variance / spread;
		return ratio * std::sqrt(ratio) * std::exp(-glm::dot(p - center, p - center) / (2 * spread));
	};
	const PDESolver::HeatProblem problem{[&](const Vector3d& p) { return exact(p, 0); }, exact};
	const bool probes = options.sampling.method == PDESolver::WALK_ON_PROBES;
	std::cout << "CPU 3D heat " << (probes ? "WoP" : "WoS") << " | " << slice.points.size() << " queries | " << options.frames
	          << " frames | t = 0 to " << options.duration << " | " << options.sampling.walks
	          << (probes ? " walks per probe | seed " : " walks per query | seed ") << options.sampling.seed
	          << " | CPU threads " << c.workers << std::endl;
	const auto start = std::chrono::steady_clock::now();
	const auto result = solver.SolveHeat(problem, slice, options);
	const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
	std::cout << "Solve time " << seconds << " s | " << result.frames.back().paths
	          << " paths shared across frames | " << result.steps << " sphere samples\n";
	if (probes)
		std::cout << result.frames.back().probes << " probes | " << result.frames.back().reused << " reused exits\n";
	std::vector<PDEImage> frames;
	frames.reserve(result.frames.size());
	for (int i = 0; i < options.frames; ++i)
	{
		const double t = options.duration * (double(i) / (options.frames - 1));
		frames.emplace_back(slice, result.frames[i], [&](const Vector3d& p) { return exact(p, t); }, t);
	}
	PDEImage::ShareScales(frames);
	Present(c, interactive, frames);
}

// Load the boundary first so the interactive slice prompt can show this mesh's X range.
bool RunSolver(Config& c, bool interactive)
{
	Scene scene;
	SceneObject* boundary = scene.CreateSceneObject(Vector3f(0), Vector3f(0), 1.0f);
	boundary->CreatePrimitivesFromMesh(c.mesh.string(), true);
	const PDESolver solver(*boundary);
	const auto box = solver.GetBVH().GetBounds();
	if (interactive && !AskSettings(c, box))
		return false;
	const double x = c.slice.value_or((double(box.min.x) + box.max.x) * 0.5);
	if (c.kind == HEAT)
	{
		RunHeat(c, solver, solver.MakeSlice(c.heatSize, x), interactive);
		return true;
	}
	const auto slice = solver.MakeSlice(c.size, x);
	const auto problem = GetProblem(c, box);
	std::cout << "CPU " << (c.options.method == PDESolver::WALK_ON_SPHERES ? "WoS" : "WoP") << " | "
	          << slice.points.size() << " queries | " << c.options.walks << " walks per "
	          << (c.options.method == PDESolver::WALK_ON_SPHERES ? "query" : "probe") << " | seed "
	          << c.options.seed << " | CPU threads " << c.workers << std::endl;
	const auto start = std::chrono::steady_clock::now();
	const auto result = solver.Solve(problem, slice.points, c.options, c.workers);
	const auto seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
	std::cout << "Solve time " << seconds << " s | " << result.paths << " paths";
	if (result.probes)
		std::cout << " | " << result.probes << " probes | " << result.reused << " reused exits";
	std::cout << '\n';
	std::vector<PDEImage> frames;
	frames.emplace_back(slice, result, problem.boundary);
	Present(c, interactive, frames);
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
			if (std::string(argv[i]) == "--case")
				SetOption(c, argv[i], argv[i + 1]);
		}
		// Validate against the final case so the order of flags does not matter.
		for (int i = 1; i < argc; i += 2)
		{
			const std::string key = argv[i];
			if (key == "--case")
				continue;
			const bool heatOption = key == "--duration" || key == "--diffusivity" || key == "--frames";
			if ((heatOption && c.kind != HEAT) ||
			    (key == "--absorption" && c.kind != SCREENED) ||
			    (key == "--drift" && c.kind != ADVECTION) ||
			    (key == "--diffusion" && c.kind != ANISOTROPIC))
				throw std::invalid_argument(key + " does not apply to " + problems[c.kind]);
			SetOption(c, key, argv[i + 1]);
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

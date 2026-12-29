#include "PDEConsole.h"
#include <charconv>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace PDEConsole
{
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
  --method wos|wop|stwop      Defaults to wop for steady, wos for heat, stwop for pulse
  --case harmonic|poisson|constant|screened|advection|anisotropic|heat|pulse
  --absorption A              Screened Poisson strength, positive (4)
  --drift B                   Advection along Z, signed Peclet number (2)
  --diffusion D               Anisotropic Y/X diffusivity ratio, positive (4)
  --size N                    Slice width in pixels. Steady 2 to 2048 (128), heat 8 to 160 (80)
  --diffusivity D             Heat diffusivity in normalized coordinates (0.1)
  --duration T                Heat simulation end time, positive (0.2)
  --frames N                  Heat snapshots including both endpoints, 2 to 241 (61)
  --on T                      Pulse only. Start heating at time T >= 0 (0)
  --off T                     Pulse only. Stop after onset (0.1), or 0 for a sustained step
  --profile uniform|ramp      Pulse only. Unit boundary or a rise along +Z (uniform)
  --slice X                   Object-space x coordinate (default: box midpoint)
  --walks N                   Per point for WoS, per probe for WoP and ST-WoP (32 steady, 128 heat)
  --epsilon E                 Boundary tolerance in OBJ units (0.0005)
  --seed N                    Unsigned 64-bit seed (1)
  --threads N                 CPU threads, from 1 to the hardware thread count (default: all)
  --save yes|no               Save both files, final frame for heat (yes for scripted runs)
  --out PREFIX                Write PREFIX.csv and PREFIX.bmp (field)

Space-time Walk on Probes (stwop) works with both heat cases.
  heat   Start with a Gaussian hot spot. Cache interior spheres as well
         as exits to sample a nonuniform initial field. All meshes have
         an exact Gaussian reference.
  pulse  Start from zero. Cache delays and boundary points for surface
         heating. Choose cube for exact errors. Other meshes show estimates.
         ST-WoP pulse CSVs include du_dt and du_dkappa sensitivities.
In guided mode, edit the clock and replay without retracing the mesh.

  PDESolver --mesh spot --case heat --method stwop --walks 60 --save no
  PDESolver --mesh cube --case heat --method stwop --walks 23 --save no
  PDESolver --mesh cube --case pulse --method stwop --on 0.02 --off 0.14 --profile ramp
  PDESolver --mesh spot --case pulse --off 0 --save no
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
		if (c.IsHeat())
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
	else if (key == "--on" || key == "--off")
	{
		const double number = ParseReal(value);
		if (number < 0)
			throw std::invalid_argument("Enter a nonnegative time.");
		if (key == "--on")
			c.pulse.on = number;
		else
			c.pulse.off = number;
	}
	else if (key == "--profile")
	{
		if (value == "1" || value == "uniform")
			c.pulse.profile = HeatPulse::Profile::Uniform;
		else if (value == "2" || value == "ramp")
			c.pulse.profile = HeatPulse::Profile::Ramp;
		else
			throw std::invalid_argument("Choose 1 (uniform) or 2 (ramp).");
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
		if (c.IsHeat() && (value == "3" || value == "stwop" || value == "ST-WoP"))
			c.Sampling().method = PDESolver::SPACE_TIME_WALK_ON_PROBES;
		else if (value == "1" || value == "wop" || value == "WoP")
			c.Sampling().method = PDESolver::WALK_ON_PROBES;
		else if (value == "2" || value == "wos" || value == "WoS")
			c.Sampling().method = PDESolver::WALK_ON_SPHERES;
		else
			throw std::invalid_argument(c.IsHeat() ? "Choose 1 (wop), 2 (wos) or 3 (stwop)." :
			                            "Choose 1 (wop) or 2 (wos). ST-WoP requires case 7 or 8.");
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
		else if (value == "8" || value == "pulse" || value == "Pulse")
			c.kind = PULSE;
		else
			throw std::invalid_argument("Choose a problem from 1 to 8.");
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

void ParseArguments(Config& c, int argc, char** argv)
{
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
		const bool pulseOption = key == "--on" || key == "--off" || key == "--profile";
		if ((heatOption && !c.IsHeat()) || (pulseOption && c.kind != PULSE) ||
		    (key == "--absorption" && c.kind != SCREENED) ||
		    (key == "--drift" && c.kind != ADVECTION) ||
		    (key == "--diffusion" && c.kind != ANISOTROPIC))
			throw std::invalid_argument(key + " does not apply to " + problems[c.kind]);
		SetOption(c, key, argv[i + 1]);
	}
}
} // namespace PDEConsole

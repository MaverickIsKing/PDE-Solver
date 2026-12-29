#include "PDEConsole.h"
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace PDEConsole
{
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

bool AskSave(Config& c)
{
	// Saving is opt-in for each solve, even when reusing the last settings.
	if (c.kind == PULSE && c.IsIntegrated())
		std::cout << "\nThe CSV also shows how temperature changes with time and normalized diffusivity.\n";
	const auto save = AskYesNo(c.IsHeat() ?
	    "\nSave the final heat frame as BMP and CSV? Press Enter to skip saving." :
	    "\nSave the BMP image and CSV samples? Press Enter to skip saving.");
	if (!save.has_value())
		return false;
	c.saveFiles = *save;
	if (!c.saveFiles)
		return true;
	while (Ask(c, "--out", "Output prefix", c.out.string(),
	           "Enter a name without an extension. For example, results/spot creates\n"
	           "results/spot.bmp (field image) and results/spot.csv (field samples)."))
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

bool AskClock(Config& c)
{
	return Ask(c, "--diffusivity", "Thermal diffusivity", c.heat.diffusivity,
	           "Positive diffusivity in normalized mesh units. Larger values spread heat faster.") &&
	       Ask(c, "--duration", "End time", c.heat.duration,
	           "Simulate from time zero to this positive time.") &&
	       Ask(c, "--frames", "Frames", c.heat.frames,
	           "Choose 2 to 241 snapshots including the start and end. More frames smooth the animation.");
}

bool AskPulse(Config& c)
{
	std::cout << "\nThe object starts at zero temperature. Heating changes its surface temperature.\n"
	          << "The bundled cube has an exact solution for comparison. Other meshes show estimates.\n";
	const char* name = c.pulse.profile == HeatPulse::Profile::Uniform ? "1 Uniform" : "2 Ramp";
	if (!Ask(c, "--profile", "Surface profile", name,
	         "1  Uniform sets the whole surface to 1.\n"
	         "2  Ramp increases the temperature along +Z, with a hotter positive side.") ||
	    !Ask(c, "--on", "Heating starts", c.pulse.on,
	         "Enter a nonnegative start time. Use 0 to switch on immediately."))
		return false;
	if (c.pulse.on >= c.heat.duration)
		std::cout << "Heating starts at or after the final frame. The interior will stay at zero.\n";
	if (c.pulse.off <= c.pulse.on)
		c.pulse.off = 0;
	const double previous = c.pulse.off;
	while (Ask(c, "--off", "Heating stops", c.pulse.off,
	           "Enter a time after the start to cool the surface back to zero, or 0 to keep heating."))
	{
		if (c.pulse.off == 0 || c.pulse.off > c.pulse.on)
			return true;
		std::cout << "The stop time must be later than the start. Use 0 to leave the heat on.\n";
		c.pulse.off = previous;
	}
	return false;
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
	         "7  Heat equation follows a Gaussian hot spot. Use ST-WoP to replay time settings.\n"
	         "8  Boundary heating switches a surface heater on and off. Try ST-WoP for fast replay."))
		return false;
	std::string methods = "1  Walk on Probes (WoP) shares samples across points.\n"
	                      "2  Walk on Spheres (WoS) starts independent walks at each point.";
	if (c.IsHeat())
		methods += "\n3  Space-time Walk on Probes (ST-WoP) shares paths across points, frames and edits.";
	const std::string number = c.IsIntegrated() ? "3 " : c.Sampling().method == PDESolver::WALK_ON_PROBES ? "1 " : "2 ";
	if (!Ask(c, "--method", "Method", number + c.MethodName(), methods))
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
	if (c.IsHeat())
	{
		if (c.kind == HEAT && c.IsIntegrated())
			std::cout << "\nST-WoP samples the initial heat inside each probe and weights the paths that leave it.\n"
			          << "It stores spheres along each path. More walks use more memory.\n"
			          << "For similar animation error to 128 WoS walks at the default settings,\n"
			          << "try 60 walks per probe on Spot or 23 on the cube.\n"
			          << "After playback, change the time settings or diffusivity without retracing the mesh.\n"
			          << "The preview compares every frame with the exact Gaussian.\n";
		else if (c.IsIntegrated())
			std::cout << "\nST-WoP integrates travel time inside a probe and stores the remaining delay and boundary point.\n"
			          << "After playback, edit heating or time settings without retracing the mesh.\n";
		else
			std::cout << (c.Sampling().method == PDESolver::WALK_ON_PROBES ?
			              "\nHeat WoP shares probe exits across points and samples each point's travel time.\n" :
			              "\nHeat WoS traces separate paths per point and reuses them across frames.\n");
		if (!AskClock(c) || (c.kind == PULSE && !AskPulse(c)))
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
	const bool probes = sampling.method != PDESolver::WALK_ON_SPHERES;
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
	return AskSave(c);
}

std::optional<bool> AskReplay(Config& c)
{
	const auto edit = AskYesNo(c.kind == HEAT ? "\nEdit Gaussian time settings and replay the same cached paths?" :
	                                          "\nEdit the pulse or time settings and replay the same cached paths?");
	if (!edit.value_or(false))
		return edit;
	if (!AskClock(c) || (c.kind == PULSE && !AskPulse(c)) || !AskSave(c))
		return std::nullopt;
	return true;
}
} // namespace PDEConsole

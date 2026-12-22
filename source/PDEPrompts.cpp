#include "PDESettings.h"
#include "PDEPreview.h"
#include <sstream>
#include <stdexcept>

namespace PDEApp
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
	else if (c.mesh == c.meshDirectory / "blub.obj")
		current = "3 Blub";
	else if (c.IsStudio()) current = "4 Studio";
	else if (c.IsPlane()) current = "5 Plane";
	if (!Ask(c, "--mesh", "Model", current,
	         "Local color edit    5  Propeller plane    4  Studio part    or paste a 3DGS PLY path\n"
	         "Mesh PDEs           1  Spot               2  Cube           3  Blub    or paste an OBJ path"))
		return false;
	// A slice from the last mesh might lie outside the new one.
	if (c.mesh != oldMesh)
	{
		c.slice.reset();
		c.source.reset();
		if (c.IsStudio() || c.IsPlane() || c.IsPLY())
			c.kind = EDIT;
		else if (c.kind == COMPARE || c.kind == EDIT)
			c.kind = HARMONIC;
	}
	return true;
}

bool OutputExists(const Config& c)
{
	const auto prefix = c.out.string();
	return (c.kind != EDIT && fs::exists(prefix + ".csv")) || fs::exists(prefix + ".bmp") ||
	       (c.GaussianCase() && fs::exists(prefix + ".ply"));
}

bool AskProblem(Config& c)
{
	const auto current = c.kind == EDIT ? std::string("edit") : std::to_string(int(c.kind) + 1) + " " + problems[c.kind];
	if (c.IsStudio() || c.IsPlane() || c.IsPLY())
		return Ask(c, "--case", "Problem", current,
		           std::string(PDEPreview::Available() ?
		               "Choose edit to paint on the right. Press Esc when finished.\n" :
		               "Without a window, edit paints one sample at the center of the image.\n") +
		           "Other tools    8  Graph heat    9  Volume    10  Restore" +
		           (c.IsPLY() ? "" : "    11  Camera check"));
	return Ask(c, "--case", "Problem", current,
	         "1  Harmonic solves Laplace's equation with no internal source.\n"
	         "2  Poisson adds a uniform source of 3.\n"
	         "3  Constant checks that the solution stays at 1 everywhere.\n"
	         "4  Screened Poisson pulls the field toward an equilibrium of 0.2.\n"
	         "5  Advection-diffusion transports the field along the Z axis.\n"
	         "6  Anisotropic diffusion changes how fast the field spreads along Y.\n"
	         "7  Heat equation follows a hot spot as it diffuses over time.\n"
	         "For surfaces    8  Graph heat    9  Gaussian volume    10  Color restoration.\n"
	         "Cases 1-7 need a closed OBJ.");
}

bool AskMethod(Config& c)
{
	return Ask(c, "--method", "Method", c.Sampling().method == PDESolver::WALK_ON_PROBES ? "1 WoP" : "2 WoS",
	         "1  Walk on Probes (WoP) shares samples across points.\n"
	         "2  Walk on Spheres (WoS) starts independent walks at each point.");
}

bool AskSettings(Config& c, const AABB& box)
{
	if (!AskMethod(c))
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

	return true;
}

bool AskGaussian(Config& c)
{
	if (c.kind == COMPARE)
	{
		if (!c.IsStudio() && !c.IsPlane())
			throw std::invalid_argument("Choose mesh 4 (studio photos) or 5 (plane) for case 11.");
		std::cout << (c.IsStudio() ? "17 training photos and 6 held-out photographs." :
		                              "A custom plane with separate ray-traced reference views.")
		          << " Fixed cameras at 380 pixels. No added noise.\n";
		return Ask(c, "--splats", "New surface samples", c.SplatCount(),
		           "Use 0 to load fitted Gaussian splats without a mesh. Enter 1024 to 100000 to refit on the OBJ.") &&
		       Ask(c, "--strength", "Color smoothing", c.Strength(),
		           "Positive weight for both PCG and WoP. Larger values smooth more and can soften edges.");
	}
	if (!c.IsPLY() && !Ask(c, "--splats", "Surface splats", c.SplatCount(),
	         "Sample 1 to 1000000 oriented Gaussians on the OBJ. More splats capture finer geometry."))
		return false;
	const bool fish = c.IsBlub();
	std::string texture = c.texture.empty() ? "none" : c.texture.string();
	if (fish && c.texture == c.sampleTexture)
		texture = c.clownfish ? "clownfish" : "original";
	if (!c.IsPLY() && c.mesh != c.meshDirectory / "cube.obj" &&
	    !Ask(c, "--texture", "Surface texture", texture, fish ?
	         "Use clownfish for orange and white bands or original for blue. A PNG/JPEG path or none also works." :
	         "Use an OBJ's UV coordinates with a PNG or JPEG. Type none for neutral surface colors."))
		return false;
	if (c.kind == GAUSSIAN)
	{
		std::ostringstream source;
		if (c.source)
			source << c.source->x << ',' << c.source->y << ',' << c.source->z;
		else
			source << "auto";
		if (!Ask(c, "--source", "Heat source", source.str(),
		         "Type auto for a spot on the +X side or x,y,z in model units. The nearest splat gets peak heat."))
			return false;
		if (!Ask(c, "--radius", "Heat width", c.radius,
		         "Positive standard deviation as a fraction of the longest half-extent. Try 0.1 to 0.3."))
			return false;
		if (!Ask(c, "--diffusivity", "Graph diffusivity", c.graph.diffusivity,
		         "Use a positive number. Larger values move heat faster between connected splats."))
			return false;
		if (!Ask(c, "--duration", "End time", c.graph.duration,
		         "Enter a positive time. Larger values let heat spread further across the graph."))
			return false;
		if (!Ask(c, "--frames", "Frames", c.graph.frames,
		         "Choose 2 to 241 frames, including both endpoints. More frames reduce the implicit time step."))
			return false;
	}
	else if (c.kind == RESTORE)
	{
		if (!Ask(c, "--noise", "RGB noise", c.noise,
		         "Use 0 to filter the original colors directly. A value up to 0.5 adds noise for a test against the original."))
			return false;
		if (!Ask(c, "--strength", "Color smoothing", c.Strength(),
		         "Positive values smooth neighboring colors. The default follows added noise up to 3.\n"
		         "With no added noise, start at 0.35. Strong smoothing can blur narrow markings."))
			return false;
	}
	else
	{
		if (!AskMethod(c))
			return false;
		if (!Ask(c, "--variation", "Diffusivity variation", c.variation,
		         "Choose 0 to 0.7. Zero keeps diffusion uniform. Larger values increase its variation along Y."))
			return false;
	}
	if (c.IsPLY() && !Ask(c, "--up", "World up", c.camera.UpName(),
	         "Use x, y, z, -x, -y or -z. Try -y for an upside-down capture. U cycles these in the preview."))
		return false;
	return Ask(c, "--size", "Image size", c.renderSize,
	           "Choose 2 to 2048 pixels per side. This changes only the rendered image.") &&
	       Ask(c, "--yaw", "Camera yaw", c.camera.yaw,
	           "Horizontal orbit in degrees, from +X toward +Z. A and D rotate during preview.") &&
	       Ask(c, "--pitch", "Camera pitch", c.camera.pitch,
	           "Elevation from -89 to 89 degrees. W and S move higher or lower during preview.") &&
	       Ask(c, "--zoom", "Camera zoom", c.camera.zoom,
	           "Choose 0.1 to 3. A larger number brings the camera closer. Use +/- during preview.");
}

bool AskSamplingAndSave(Config& c)
{
	const auto& sampling = c.Sampling();
	const bool probes = sampling.method == PDESolver::WALK_ON_PROBES;
	if (!Ask(c, "--walks", probes ? "Walks per probe" : "Walks per point", sampling.walks,
	         "Choose at least 1 path. More walks usually reduce noise but take longer."))
		return false;
	if (c.kind == COMPARE && !Ask(c, "--sweeps", "Refinement sweeps", c.sweeps,
	         "Choose 0 for pure WoP. Each extra sweep averages neighboring estimates to reduce sampling error."))
		return false;
	if (!c.GraphCase() && !Ask(c, "--epsilon", "Boundary tolerance (epsilon)", sampling.epsilon,
	         c.kind == GAUSSIAN_VOLUME ? "Stop within this positive distance of the padded cube in normalized units." :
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

// For local painting, wait until the user sees the result before asking.
bool AskSave(Config& c)
{
	const auto save = AskYesNo(c.kind == EDIT ?
	    "\nSave the edited BMP and 3DGS PLY? Press Enter to skip saving." : c.kind == COMPARE ?
	    "\nSave the comparison BMP, scores CSV and WoP PLY? Press Enter to skip saving." : c.GaussianCase() ?
	    "\nSave the final BMP, CSV and recolored 3DGS PLY? Press Enter to skip saving." : c.kind == HEAT ?
	    "\nSave the final heat frame as BMP and CSV? Press Enter to skip saving." :
	    "\nSave the BMP image and CSV samples? Press Enter to skip saving.");
	if (!save.has_value())
		return false;
	c.saveFiles = *save;
	if (!c.saveFiles)
		return true;
	while (Ask(c, "--out", "Output prefix", c.out.string(),
	           c.kind == EDIT ? "Use a new name without an extension for the image and edited model." :
	           c.GaussianCase() ? "Enter a name without an extension for the image, samples and 3D model." :
	           "Enter a name without an extension. For example, results/spot creates\n"
	           "results/spot.bmp (field image) and results/spot.csv (samples and errors)."))
	{
		if (WouldReplaceInput(c))
		{
			std::cout << "Choose a different output name to protect the input model.\n";
			c.out += "_solved";
			continue;
		}
		if (!OutputExists(c))
			return true;
		const auto overwrite = AskYesNo("Output already exists. Replace it? Enter N to pick another name.");
		if (!overwrite.has_value())
			return false;
		if (*overwrite)
			return true;
		// After declining, Enter should always offer a safe way forward.
		const auto prefix = c.out.string();
		for (size_t i = 1; OutputExists(c); ++i)
			c.out = prefix + "_" + std::to_string(i);
	}
	return false;
}

} // namespace PDEApp

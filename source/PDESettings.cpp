#include "PDESettings.h"
#include "GaussianCapture.h"
#include <charconv>
#include <sstream>
#include <stdexcept>
#include <string_view>

namespace PDEApp
{
void PrintHelp()
{
	std::cout << R"(PDESolver - CPU Monte Carlo on 3D meshes and Gaussian splats

Launch PDESolver without arguments for guided setup. Press Enter at each
prompt to accept the value in brackets, or type Q to quit.
Press Enter twice to paint the plane. Choose 4 for the studio part.
Enter skips saving at the interactive save prompt. MiniFB still displays
the field in a terminal when enabled. Press Esc to return.
Scripted runs and redirected input skip the window.

For scripted runs:
  --mesh FILE                 spot (default), cube, blub, studio, plane, OBJ or 3DGS PLY
  --method wos|wop            Heat defaults to wos, other cases wop. Graph supports wop only
  --case edit|harmonic|poisson|constant|screened|advection|anisotropic|heat|gaussian|gaussian-volume|restore|compare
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
  --save yes|no               Save results, final frame for heat (yes for scripted runs)
  --out PREFIX                Write PREFIX.csv and PREFIX.bmp (field), plus .ply for splats

Local color edit (plane, studio or a 3DGS PLY):
  --case edit                 Paint one dab without a window. Plane by default, 128 walks per splat
  --brush X,Y,R               Center and radius on a 512 px view (256,256,16), radius 1 to 64
  --color N                   1 red, 2 blue, 3 gold, 4 green. The edit saves a BMP and PLY only

Gaussian splatting:
  --case gaussian             Graph heat with WoP vs implicit Euler. Default for PLY
                              Defaults: 64 walks per probe, diffusivity 1, duration 18, 31 frames
  --case gaussian-volume      Spatially varying PDE in a padded box, 32 walks, normalized epsilon
  --case compare              Original, PCG and WoP versus six reference views, no added noise
                              --mesh studio (real photos) or plane (ray reference)
                              Fixed cameras, 380 px, 1 walk per launch probe
                              --splats 0 loads bundled PLYs (default), 1024 to 100000 refits on an OBJ
  --sweeps N                  RGB refinement after walks in case 11 (8). Zero runs pure WoP
  --case restore              Screened RGB graph PDE, 64 WoP walks and 32768 splats
  --noise S                   Case 10 RGB noise, 0 to 0.5 (default 0.16, zero for studio, plane and PLY)
  --strength L                Positive smoothing. Scales with noise variance up to 3 (0.35 without noise)
  --texture FILE|none         PNG/JPEG for OBJ. Blub also accepts clownfish (default) or original
  --splats N                  Sample 1 to 1000000 Gaussians from an OBJ (8192)
  --size N                    Image side in pixels from 2 to 2048 (384)
  --source X,Y,Z|auto         World-space center for graph heat, snapped to a splat (auto)
  --radius R                  Initial heat width in scene half-extents (0.2)
  --variation B               Volume coefficient variation from 0 to 0.7 (0.5)
  --up AXIS                   World up x, y, z, -x, -y or -z (y). U cycles in the preview
  --yaw DEGREES               Orbit from +X (Spot -40, Blub 35, plane 143, studio 130, other 20)
  --pitch DEGREES             Elevation from -89 to 89 (Spot/Blub 8, plane 29, studio 40, other 12)
  --zoom Z                    Camera zoom from 0.1 to 3 (plane 1.34, studio 0.95, other 1)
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

void SelectMesh(Config& c, const fs::path& file)
{
	c.mesh = file;
	c.noise = c.IsPLY() || c.IsStudio() || c.IsPlane() ? 0 : 0.16;
	c.strength.reset();
	c.sampleTexture.clear();
	c.camera = {};
	// Recognize the bundled mesh/texture pairs even if the user pastes
	// a source-tree path and the executable has its own copy of the assets.
	if (file.filename() == "spot_smooth.obj")
		c.sampleTexture = file.parent_path() / "spot_texture.png";
	else if (file.filename() == "blub.obj")
		c.sampleTexture = file.parent_path() / "blub_texture.png";
	else if (c.IsPlane())
		c.sampleTexture = file.parent_path() / "plane.png";
	if (!c.sampleTexture.empty() && !fs::is_regular_file(c.sampleTexture))
		c.sampleTexture.clear();
	c.texture = c.sampleTexture;
	c.clownfish = c.IsBlub();
	if (c.clownfish) c.camera = {35, 8, 1};
	else if (c.IsPlane()) c.camera = GaussianCapture::PLANE_CAMERA;
	else if (c.IsStudio()) c.camera = GaussianCapture::STUDIO_CAMERA;
	else if (!c.sampleTexture.empty()) c.camera = {-40, 8, 1};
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
		else if (value == "3" || value == "blub" || value == "Blub")
			file = c.meshDirectory / "blub.obj";
		else if (value == "4" || value == "studio")
			file = c.meshDirectory / "studio" / "socket.obj";
		else if (value == "5" || value == "plane")
			file = c.meshDirectory / "plane.obj";
		const bool model = (file == c.meshDirectory / "studio" / "socket.obj" && fs::is_regular_file(c.Models() / "studio.ply")) ||
		                   (file == c.meshDirectory / "plane.obj" && fs::is_regular_file(c.Models() / "plane.ply"));
		if (!model && !fs::is_regular_file(file))
			throw std::invalid_argument("Cannot find mesh file " + file.string());
		if (c.mesh != file)
			SelectMesh(c, file);
	}
	else if (key == "--texture")
	{
		if (value == "clownfish" || value == "original")
		{
			if (!c.IsBlub())
				throw std::invalid_argument("Choose mesh 3 (Blub) for a fish pattern.");
			c.texture = c.sampleTexture;
			c.clownfish = value == "clownfish";
			return;
		}
		if (value != "none" && !fs::is_regular_file(value))
			throw std::invalid_argument("Enter a PNG or JPEG filename, or none.");
		c.clownfish = false;
		c.texture = value == "none" ? "" : value;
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
		if (c.GaussianCase())
			c.renderSize = size;
		else
			c.size = size;
	}
	else if (key == "--frames")
	{
		const int frames = ParseInteger<int>(value);
		if (frames < 2 || frames > 241)
			throw std::invalid_argument("Enter a frame count from 2 to 241.");
		c.TimeSettings().frames = frames;
	}
	else if (key == "--duration" || key == "--diffusivity")
	{
		const double number = ParseReal(value);
		if (number <= 0)
			throw std::invalid_argument("Enter a positive value.");
		if (key == "--duration")
			c.TimeSettings().duration = number;
		else
			c.TimeSettings().diffusivity = number;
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
		{
			if (c.GraphCase())
				throw std::invalid_argument("Graph cases use WoP. Choose gaussian-volume to use WoS.");
			c.Sampling().method = PDESolver::WALK_ON_SPHERES;
		}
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
		else if (value == "8" || value == "gaussian")
			c.kind = GAUSSIAN;
		else if (value == "9" || value == "gaussian-volume")
			c.kind = GAUSSIAN_VOLUME;
		else if (value == "10" || value == "restore")
			c.kind = RESTORE;
		else if (value == "11" || value == "compare")
			c.kind = COMPARE;
		else if (value == "edit")
			c.kind = EDIT;
		else
			throw std::invalid_argument("Choose edit or one of the listed problem numbers.");
	}
	else if (key == "--brush")
	{
		int x, y, radius;
		char a, b;
		std::istringstream in(value);
		if (!(in >> x >> a >> y >> b >> radius) || a != ',' || b != ',' || !(in >> std::ws).eof() ||
		    x < 0 || x >= BrushStroke::SIDE || y < 0 || y >= BrushStroke::SIDE ||
		    radius < 1 || radius > BrushStroke::MAX_RADIUS)
			throw std::invalid_argument("Use X,Y,R with pixel coordinates 0 to 511 and radius 1 to 64.");
		c.dab.x0 = c.dab.x = x;
		c.dab.y0 = c.dab.y = y;
		c.dab.radius = radius;
	}
	else if (key == "--color")
	{
		const int index = ParseInteger<int>(value);
		if (index < 1 || index > 4) throw std::invalid_argument("Choose a brush color from 1 to 4.");
		c.dab.color = BrushStroke::PALETTE[index - 1];
	}
	else if (key == "--splats")
	{
		const int count = ParseInteger<int>(value);
		if (c.kind == COMPARE && count != 0 && (count < 1024 || count > 100000))
			throw std::invalid_argument("Use 0 for fitted splats or 1024 to 100000 samples for a new fit.");
		if (c.kind != COMPARE && (count < 1 || count > 1000000))
			throw std::invalid_argument("Choose 1 to 1000000 surface Gaussians.");
		c.SplatCount() = count;
	}
	else if (key == "--sweeps")
	{
		const int count = ParseInteger<int>(value);
		if (count < 0 || count > 4096) throw std::invalid_argument("Use 0 to 4096 refinement sweeps.");
		c.sweeps = count;
	}
	else if (key == "--source")
	{
		if (value == "auto")
			c.source.reset();
		else
		{
			Vector3d p;
			char comma1, comma2;
			std::istringstream in(value);
			if (!(in >> p.x >> comma1 >> p.y >> comma2 >> p.z) || comma1 != ',' || comma2 != ',' ||
			    !(in >> std::ws).eof() || !std::isfinite(glm::dot(p, p)))
				throw std::invalid_argument("Enter auto or three world coordinates separated by commas.");
			c.source = p;
		}
	}
	else if (key == "--radius")
	{
		const double radius = ParseReal(value);
		if (radius <= 0)
			throw std::invalid_argument("Use a positive initial width.");
		c.radius = radius;
	}
	else if (key == "--noise")
	{
		const double sigma = ParseReal(value);
		if (sigma < 0 || sigma > 0.5)
			throw std::invalid_argument("Use an RGB noise standard deviation from 0 to 0.5.");
		c.noise = sigma;
	}
	else if (key == "--strength")
	{
		const double strength = ParseReal(value);
		if (strength <= 0)
			throw std::invalid_argument("Choose a positive smoothing strength.");
		c.strength = strength;
	}
	else if (key == "--variation")
	{
		const double beta = ParseReal(value);
		if (beta < 0 || beta > 0.7)
			throw std::invalid_argument("Choose a variation from 0 to 0.7.");
		c.variation = beta;
	}
	else if (key == "--up")
	{
		const bool sign = !value.empty() && (value[0] == '-' || value[0] == '+');
		const int ch = value.empty() ? 0 : std::tolower(static_cast<unsigned char>(value.back()));
		if (value.size() != (sign ? 2u : 1u) || ch < 'x' || ch > 'z')
			throw std::invalid_argument("Use x, y, z, -x, -y or -z for the up direction.");
		c.camera.up = (ch - 'x' + 1) * (value[0] == '-' ? -1 : 1);
	}
	else if (key == "--yaw")
		c.camera.yaw = std::remainder(ParseReal(value), 360.0);
	else if (key == "--pitch")
	{
		const double angle = ParseReal(value);
		if (std::abs(angle) > 89)
			throw std::invalid_argument("Choose a pitch from -89 to 89 degrees.");
		c.camera.pitch = angle;
	}
	else if (key == "--zoom")
	{
		const double zoom = ParseReal(value);
		if (zoom < 0.1 || zoom > 3)
			throw std::invalid_argument("Choose a zoom from 0.1 to 3.");
		c.camera.zoom = zoom;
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

// Protect the source mesh, PLY and texture, including aliases through
// a symlink, a hard link or a relative path.
bool WouldReplaceInput(const Config& c)
{
	for (const char* ext : {".csv", ".bmp", ".ply"})
	{
		if (!c.GaussianCase() && std::string_view(ext) == ".ply") continue;
		if (c.kind == EDIT && std::string_view(ext) == ".csv") continue;
		const auto path = c.out.string() + ext;
		if (!fs::exists(path)) continue;
		if ((c.kind == COMPARE || c.kind == EDIT) && c.IsStudio() && fs::is_directory(c.mesh.parent_path()))
		{
			// Protect the calibration files and photos even through hard links.
			for (const auto& asset : fs::directory_iterator(c.mesh.parent_path()))
			{
				const auto type = asset.path().extension();
				if ((type == ".txt" || type == ".png" || type == ".md") && fs::equivalent(asset.path(), path))
					return true;
			}
		}
		if ((c.kind == COMPARE || c.kind == EDIT) && fs::is_directory(c.Models()))
			for (const auto& asset : fs::directory_iterator(c.Models()))
				if (fs::equivalent(asset.path(), path)) return true;
		if ((fs::exists(c.mesh) && fs::equivalent(c.mesh, path)) ||
		    (c.GaussianCase() && !c.texture.empty() && fs::exists(c.texture) && fs::equivalent(c.texture, path)))
			return true;
	}
	return false;
}

bool ParseArguments(Config& c, int argc, char** argv)
{
	if (argc == 2 && std::string(argv[1]) == "--help")
	{
		PrintHelp();
		return false;
	}
	bool explicitCase = false, explicitMesh = false;
	for (int i = 1; i < argc; i += 2)
	{
		if (i + 1 == argc)
			throw std::invalid_argument(std::string("Missing value for ") + argv[i]);
		const std::string key = argv[i];
		if (key == "--case") explicitCase = true;
		if (key == "--mesh") explicitMesh = true;
		if (key == "--case" || key == "--mesh")
			SetOption(c, key, argv[i + 1]);
	}
	if (!explicitCase && (c.IsStudio() || c.IsPlane())) c.kind = EDIT;
	if (c.kind == EDIT && !explicitMesh) SetOption(c, "--mesh", "plane");
	if (c.kind == EDIT && !(c.IsStudio() || c.IsPlane() || c.IsPLY()))
		throw std::invalid_argument("Use --mesh studio, plane or a 3DGS PLY for editing.");
	if (c.kind == COMPARE && !explicitMesh) SetOption(c, "--mesh", "studio");
	if (c.kind == COMPARE && !(c.IsStudio() || c.IsPlane()))
		throw std::invalid_argument("Use --mesh studio or --mesh plane for calibrated comparisons.");
	if (!explicitCase && c.IsPLY())
		c.kind = GAUSSIAN;
	// Validate against the final case so the order of flags does not matter.
	for (int i = 1; i < argc; i += 2)
	{
		const std::string key = argv[i];
		if (key == "--case" || key == "--mesh")
			continue;
		const bool heatOption = key == "--duration" || key == "--diffusivity" || key == "--frames";
		const bool camera = key == "--up" || key == "--yaw" || key == "--pitch" || key == "--zoom";
		if ((heatOption && c.kind != HEAT && c.kind != GAUSSIAN) ||
		    (camera && !c.GaussianCase()) ||
		    (c.kind == EDIT && (key == "--size" || key == "--texture" || key == "--splats")) ||
		    ((key == "--color" || key == "--brush") && c.kind != EDIT) ||
		    (c.kind == COMPARE && (camera || key == "--size" || key == "--texture")) ||
		    ((key == "--splats" || key == "--texture") && (!c.GaussianCase() || c.IsPLY())) ||
		    (key == "--slice" && c.GaussianCase()) ||
		    (key == "--epsilon" && c.GraphCase()) ||
		    (key == "--noise" && c.kind != RESTORE) ||
		    (key == "--sweeps" && c.kind != COMPARE) ||
		    (key == "--strength" && c.kind != RESTORE && c.kind != COMPARE) ||
		    ((key == "--source" || key == "--radius") && c.kind != GAUSSIAN) ||
		    (key == "--variation" && c.kind != GAUSSIAN_VOLUME) ||
		    (key == "--absorption" && c.kind != SCREENED) ||
		    (key == "--drift" && c.kind != ADVECTION) ||
		    (key == "--diffusion" && c.kind != ANISOTROPIC))
			throw std::invalid_argument(key + " does not apply to " + problems[c.kind]);
		SetOption(c, key, argv[i + 1]);
	}
	if (c.saveFiles && WouldReplaceInput(c))
		throw std::invalid_argument("Output would overwrite the input model. Use a different --out prefix.");
	return true;
}
} // namespace PDEApp

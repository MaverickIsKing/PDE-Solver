#include "PDEPreview.h"
#include "PDEImage.h"
#include <sstream>
#include <thread>

namespace fs = std::filesystem;
namespace
{
struct Options
{
	std::string model = "plane";
	OrbitCamera camera;
	GaussianRGB::Options sampling;
	unsigned workers = std::clamp(std::thread::hardware_concurrency(), 1u, 256u);
	BrushStroke stroke{256, 256, 256, 256, 16, BrushStroke::PALETTE[0], true};
	bool mirror = false, save = false, positioned = false;
	fs::path out = "edited";
};

std::string Trim(const std::string& line)
{
	const auto a = line.find_first_not_of(" \r\t"), b = line.find_last_not_of(" \r\t");
	if (a == std::string::npos) return {};
	if (a < b && line[a] == '"' && line[b] == '"') return line.substr(a + 1, b - a - 1);
	return line.substr(a, b - a + 1);
}

bool Ask(const std::string& prompt, std::string& value)
{
	std::cout << prompt << " [" << value << "] " << std::flush;
	std::string line;
	if (!std::getline(std::cin, line)) return false;
	line = Trim(line);
	if (line == "q" || line == "Q") return false;
	if (!line.empty()) value = line;
	return true;
}

bool Yes(const std::string& prompt)
{
	for (;;)
	{
		std::string answer = "no";
		if (!Ask(prompt + " (y/n)", answer) || answer == "no" || answer == "n" || answer == "N") return false;
		if (answer == "yes" || answer == "y" || answer == "Y") return true;
	}
}

template<class T>
T Number(const std::string& word, T low, T high)
{
	std::istringstream in(word);
	T value;
	char extra;
	if (!(in >> value) || in >> extra || !(value >= low && value <= high))
		throw std::invalid_argument("Out of range or invalid number " + word);
	return value;
}

bool Setting(const std::string& prompt, unsigned& value, int limit)
{
	for (;;)
	{
		std::string word = std::to_string(value);
		if (!Ask(prompt, word)) return false;
		try
		{
			value = unsigned(Number(word, 1, limit));
			return true;
		}
		catch (const std::invalid_argument&) { std::cout << "Use an integer from 1 to " << limit << ".\n"; }
	}
}

OrbitCamera View(const std::string& model)
{
	if (model == "studio") return STUDIO_CAMERA;
	if (model == "plane") return PLANE_CAMERA;
	return {};
}

bool Choose(Options& o)
{
	std::cout << "\nWoP Brush  /  Local Gaussian editing on the CPU\n"
	          << "Enter accepts each default. Q quits.\n";
	for (;;)
	{
		std::string name = "1";
		if (!Ask("1 Plane    2 Studio part    S CPU settings    or a .ply path", name)) return false;
		if (name == "s" || name == "S")
		{
			unsigned walks = unsigned(o.sampling.walks);
			if (!Setting("Threads, including the main thread (1-256)", o.workers, 256) ||
			    !Setting("Walks per splat, more reduces sampling noise (1-2048)", walks, 2048)) return false;
			o.sampling.walks = int(walks);
			continue;
		}
		o.model = name == "1" || name == "5" ? "plane" : name == "2" || name == "4" ? "studio" : name;
		return true;
	}
}

bool Parse(Options& o, int argc, char** argv)
{
	// Scripted dabs use the same brush implementation as pointer events.
	bool explicitSave = false;
	for (int i = 1; i < argc; i += 2)
	{
		const std::string key = argv[i];
		if (key == "--help" || key == "-h")
		{
			std::cout << "Run PDESolver with no arguments to open the editor. For a single CPU edit use\n"
			          << "  --mesh plane|studio|file.ply    (plane)\n"
			          << "  --brush X,Y,R  or  --erase X,Y,R  or  --through X,Y,R\n"
			          << "  Pixel X,Y in 0-511, radius 1-64. Default paints near center at radius 16.\n"
			          << "  --color 1..4  --threads 1..256  --walks 1..2048  --seed N\n"
			          << "  --yaw degrees  --pitch -89..89  --zoom 0.1..3  --up +/-1..3  --mirror yes|no\n"
			          << "  --out prefix writes new .ply and .bmp files. --save no skips saving.\n";
			return false;
		}
		if (i + 1 >= argc) throw std::invalid_argument("Missing value for " + key);
		const std::string v = argv[i + 1];
		if (key == "--mesh") o.model = v;
	}
	o.camera = View(o.model);
	for (int i = 1; i < argc; i += 2)
	{
		const std::string key = argv[i], v = argv[i + 1];
		if (key == "--mesh" || (key == "--case" && v == "edit")) continue;
		if (key == "--out")
		{
			o.out = v;
			if (!explicitSave) o.save = true;
		}
		else if (key == "--save" || key == "--mirror")
		{
			if (v != "yes" && v != "no") throw std::invalid_argument("Use yes or no with " + key);
			if (key == "--mirror") o.mirror = v == "yes";
			else { o.save = v == "yes"; explicitSave = true; }
		}
		else if (key == "--threads") o.workers = unsigned(Number(v, 1, 256));
		else if (key == "--walks") o.sampling.walks = Number(v, 1, 2048);
		else if (key == "--seed") o.sampling.seed = uint64_t(Number(v, 0LL, 4294967295LL));
		else if (key == "--yaw") o.camera.yaw = Number(v, -360.0, 360.0);
		else if (key == "--pitch") o.camera.pitch = Number(v, -89.0, 89.0);
		else if (key == "--zoom") o.camera.zoom = Number(v, 0.1, 3.0);
		else if (key == "--up")
		{
			o.camera.up = Number(v, -3, 3);
			if (!o.camera.up) throw std::invalid_argument("Choose a signed up axis from 1 to 3.");
		}
		else if (key == "--color") o.stroke.color = BrushStroke::PALETTE[Number(v, 1, 4) - 1];
		else if (key == "--brush" || key == "--erase" || key == "--through")
		{
			std::istringstream in(v);
			char a, b, extra;
			auto& s = o.stroke;
			if (o.positioned || !(in >> s.x >> a >> s.y >> b >> s.radius) || in >> extra || a != ',' || b != ',')
				throw std::invalid_argument("Specify one brush or eraser as X,Y,R.");
			s.x0 = s.x;
			s.y0 = s.y;
			s.erase = key != "--brush";
			s.through = key == "--through";
			o.positioned = true;
		}
		else throw std::invalid_argument("Unknown option " + key + ". Run PDESolver --help.");
	}
	return true;
}

void Save(const fs::path& prefix, const GaussianScene& scene, const std::vector<double>& confidence,
          const GaussianBrush& brush)
{
	if (prefix.filename().empty() || prefix.filename() == "." || prefix.filename() == "..")
		throw std::invalid_argument("Supply a filename prefix.");
	const auto ply = fs::path(prefix).concat(".ply"), bmp = fs::path(prefix).concat(".bmp");
	const bool model = brush.Graph().Active() != 0;
	// Refuse every existing path, including the input model and hard links.
	if (fs::exists(fs::symlink_status(bmp)) || (model && fs::exists(fs::symlink_status(ply))))
		throw std::runtime_error("Output exists. Choose a new prefix.");
	if (prefix.has_parent_path()) fs::create_directories(prefix.parent_path());
	const auto temp = fs::path(prefix).concat(".saving");
	if (!fs::create_directory(temp)) throw std::runtime_error("Choose another output prefix.");
	const auto frame = temp / "view.bmp", data = temp / "model.ply";
	auto clean = [&] {
		std::error_code ignored;
		fs::remove(frame, ignored);
		fs::remove(data, ignored);
		fs::remove(temp, ignored);
	};
	try
	{
		PDEImage::SaveBitmap(frame, BrushStroke::SIDE, brush.Edited());
		if (model) scene.SavePLY(data, brush.Colors(), confidence, brush.Graph().Erased());
		fs::copy_file(frame, bmp);
		if (model)
		{
			try { fs::copy_file(data, ply); }
			catch (...)
			{
				std::error_code ignored;
				fs::remove(bmp, ignored);
				throw;
			}
		}
	}
	catch (...) { clean(); throw; }
	clean();
	std::cout << "Saved " << bmp << '\n';
	if (model) std::cout << "Saved " << ply << '\n';
	else std::cout << "No active splats remain. Only the bitmap was saved.\n";
}

void Run(const Options& o, const fs::path& models, bool guided)
{
	const bool bundled = o.model == "plane" || o.model == "studio";
	const auto path = bundled ? models / (o.model + ".ply") : fs::path(o.model);
	std::vector<double> confidence;
	const auto scene = GaussianScene::LoadPLY(path, &confidence);
	std::cout << scene.splats.size() << " Gaussians, " << o.workers << " CPU threads, "
	          << o.sampling.walks << " walks per splat.\n" << std::flush;
	GaussianBrush brush(scene, confidence, o.workers);
	if (guided && PDEPreview::Available())
	{
		Display display(brush, o.camera, o.sampling, o.mirror);
		PDEPreview::Show(display);
		if (!brush.Changed()) { std::cout << "No edits to save.\n"; return; }
	}
	else
	{
		brush.SetCamera(o.camera, o.mirror);
		auto s = o.stroke;
		// An unattended demonstration should still hit an off-center object.
		if (!o.positioned && !brush.Picks().empty())
		{
			const auto distance = [](const auto& p) {
				return (p.x - 256) * (p.x - 256) + (p.y - 256) * (p.y - 256);
			};
			const auto& points = brush.Picks();
			const auto& p = *std::min_element(points.begin(), points.end(),
			                                 [&](auto a, auto b) { return distance(a) < distance(b); });
			s.x = s.x0 = p.x;
			s.y = s.y0 = p.y;
		}
		if (!brush.Paint(s, o.sampling)) throw std::runtime_error("No splats under the brush.");
		std::cout << brush.Rows().size() << " splats " << (s.erase ? "removed" : "painted");
		if (!s.erase) std::cout << ", WoP solve " << brush.LastMilliseconds() << " ms";
		std::cout << ".\n";
	}
	if (!guided)
	{
		if (o.save) Save(o.out, scene, confidence, brush);
		return;
	}
	while (Yes("Save a new bitmap and edited PLY?"))
	{
		std::string name = o.out.string();
		if (!Ask("Output prefix without extension (existing files are protected)", name)) return;
		try { Save(name, scene, confidence, brush); return; }
		catch (const std::exception& e) { std::cout << "Could not save. " << e.what() << '\n'; }
	}
	std::cout << "No files saved.\n";
}
} // namespace

int main(int argc, char** argv)
try
{
	auto models = fs::absolute(argv[0]).parent_path() / "scenes" / "models";
	if (!fs::is_regular_file(models / "plane.ply")) models = "scenes/models";
	Options o;
	if (argc > 1)
	{
		if (Parse(o, argc, argv)) Run(o, models, false);
		return 0;
	}
	while (Choose(o))
	{
		o.camera = View(o.model);
		try { Run(o, models, true); break; }
		catch (const std::exception& e) { std::cout << "Could not edit. " << e.what() << '\n'; }
	}
	return 0;
}
catch (const std::exception& e)
{
	std::cerr << "PDESolver failed. " << e.what() << '\n';
	return 1;
}

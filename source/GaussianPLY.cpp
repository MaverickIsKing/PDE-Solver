#include "GaussianScene.h"
#include <cstring>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>

namespace
{
// Decode scalar vertex records by property name. Trained models often
// contain normals and extra optimizer fields before the SH coefficients.
struct Property
{
	size_t column, offset, bytes;
	bool floating;
};

struct Header
{
	bool binary = false;
	size_t count = 0, stride = 0;
	std::map<std::string, Property> props;

	explicit Header(std::istream& input)
	{
		std::string line;
		if (!std::getline(input, line) || (line != "ply" && line != "ply\r"))
			throw std::runtime_error("Expected a PLY header.");
		bool format = false, vertex = false, done = false;
		while (std::getline(input, line))
		{
			std::istringstream words(line);
			std::string key, type, name;
			words >> key;
			if (key == "end_header")
			{
				done = true;
				break;
			}
			if (key == "format")
			{
				words >> type >> name;
				binary = type == "binary_little_endian";
				if ((!binary && type != "ascii") || name != "1.0" || format)
					throw std::runtime_error("Use ASCII or binary_little_endian PLY 1.0.");
				format = true;
			}
			else if (key == "element")
			{
				words >> type;
				vertex = type == "vertex";
				if (vertex)
				{
					if (count || !(words >> count) || count == 0 || count > 10000000)
						throw std::runtime_error("Invalid PLY vertex count (expected 1 to 10000000).");
				}
				else if (!count)
					throw std::runtime_error("The first PLY element must be vertex.");
			}
			else if (key == "property" && vertex)
			{
				words >> type >> name;
				size_t bytes = 0;
				const bool real = type == "float" || type == "float32" || type == "double" || type == "float64";
				if (type == "double" || type == "float64") bytes = 8;
				else if (real || type == "uint" || type == "int" || type == "uint32" || type == "int32") bytes = 4;
				else if (type == "ushort" || type == "short" || type == "uint16" || type == "int16") bytes = 2;
				else if (type == "uchar" || type == "char" || type == "uint8" || type == "int8") bytes = 1;
				if (!bytes || name.empty() || props.size() >= 512 ||
				    !props.emplace(name, Property{props.size(), stride, bytes, real}).second)
					throw std::runtime_error("Unsupported or duplicate PLY vertex property " + name);
				stride += bytes;
			}
		}
		if (!format || !count || !done)
			throw std::runtime_error("Incomplete Gaussian PLY header.");
	}

	Property Find(const std::string& name) const
	{
		auto found = props.find(name);
		if (found == props.end() || !found->second.floating)
			throw std::runtime_error("Expected a 3DGS PLY with floating-point " + name + ".");
		return found->second;
	}
};

template <class T>
T ReadLittle(const char* p)
{
	T value;
	std::memcpy(&value, p, sizeof(value));
	return value;
}

void CheckByteOrder()
{
	const uint16_t one = 1;
	if (*reinterpret_cast<const unsigned char*>(&one) != 1)
		throw std::runtime_error("Binary splat files need a little-endian host.");
}
} // namespace

GaussianScene GaussianScene::LoadPLY(const std::filesystem::path& path, std::vector<double>* confidence)
{
	std::ifstream input(path, std::ios::binary);
	if (!input)
		throw std::runtime_error("Cannot open Gaussian PLY " + path.string());
	const Header header(input);
	if (header.binary)
		CheckByteOrder();
	const auto x = header.Find("x"), y = header.Find("y"), z = header.Find("z");
	const auto opacity = header.Find("opacity");
	const auto group = [&](const std::string& prefix, size_t count) {
		std::vector<Property> properties;
		for (size_t i = 0; i < count; ++i)
			properties.push_back(header.Find(prefix + std::to_string(i)));
		return properties;
	};
	const auto dc = group("f_dc_", 3), scale = group("scale_", 3), rot = group("rot_", 4);
	size_t restCount = 0;
	for (const auto& prop : header.props)
		if (prop.first.find("f_rest_") == 0)
			++restCount;
	if (restCount != 0 && restCount != 9 && restCount != 24 && restCount != 45)
		throw std::runtime_error("Expected complete spherical harmonics of degree 0 through 3.");
	const auto rest = group("f_rest_", restCount);
	const size_t terms = restCount / 3;
	const bool hasBoundary = header.props.count("boundary") != 0;
	const bool hasConductivity = header.props.count("conductivity") != 0;
	const auto boundary = hasBoundary ? header.Find("boundary") : Property{};
	const auto conductivity = hasConductivity ? header.Find("conductivity") : Property{};

	// Optional training support travels with a fitted model. Ordinary
	// 3DGS files still load without it and use uniform data fidelity.
	const bool weighted = confidence && header.props.count("pde_confidence");
	const auto support = weighted ? header.Find("pde_confidence") : Property{};
	std::vector<double> weights;
	if (weighted) weights.reserve(header.count);
	GaussianScene scene;
	std::vector<char> record(header.stride);
	std::vector<double> row(header.props.size());
	if (header.binary)
	{
		const auto start = input.tellg();
		input.seekg(0, std::ios::end);
		if (input.tellg() - start < std::streamoff(header.stride * header.count))
			throw std::runtime_error("Truncated binary PLY vertex data.");
		input.seekg(start);
		scene.splats.reserve(header.count);
		scene.harmonics.reserve(header.count * terms);
	}
	for (size_t i = 0; i < header.count; ++i)
	{
		if (header.binary)
		{
			if (!input.read(record.data(), record.size()))
				throw std::runtime_error("Truncated binary PLY vertex data.");
		}
		else
		{
			std::string line;
			if (!std::getline(input, line))
				throw std::runtime_error("Missing ASCII PLY vertex.");
			std::istringstream fields(line);
			for (auto& v : row)
				if (!(fields >> v))
					throw std::runtime_error("Invalid ASCII PLY vertex " + std::to_string(i));
		}
		const auto get = [&](const Property& p) {
			const char* data = record.data() + p.offset;
			const double value = !header.binary ? row[p.column] :
			                     (p.bytes == 8 ? ReadLittle<double>(data) : ReadLittle<float>(data));
			if (!std::isfinite(value) || std::abs(value) > FLT_MAX)
				throw std::runtime_error("Non-finite Gaussian attribute at vertex " + std::to_string(i));
			return float(value);
		};
		Gaussian g;
		g.center = {get(x), get(y), get(z)};
		g.logit = get(opacity);
		const double alpha = g.logit;
		g.opacity = float(1.0 / (1.0 + std::exp(-alpha)));
		for (int k = 0; k < 3; ++k)
		{
			g.dc[k] = get(dc[k]);
			g.scale[k] = std::exp(get(scale[k]));
			if (!(g.scale[k] > 0 && std::isfinite(g.scale[k])))
				throw std::runtime_error("Invalid Gaussian log scale.");
		}
		const glm::dquat rotation(get(rot[0]), get(rot[1]), get(rot[2]), get(rot[3]));
		if (!(glm::length(rotation) > 0))
			throw std::runtime_error("A Gaussian has a zero quaternion.");
		g.rotation = glm::quat(glm::normalize(rotation));
		if (hasBoundary)
			g.boundary = get(boundary);
		if (hasConductivity)
			g.conductivity = get(conductivity);
		if (g.boundary < 0 || g.boundary > 1 || g.conductivity <= 0)
			throw std::runtime_error("Use boundary scores in [0,1] and positive conductivity.");
		if (weighted)
		{
			const double value = get(support);
			if (!(value > 0)) throw std::runtime_error("Expected positive PLY training confidence.");
			weights.push_back(value);
		}
		scene.splats.push_back(g);
		for (size_t k = 0; k < terms; ++k)
			scene.harmonics.emplace_back(get(rest[k]), get(rest[k + terms]), get(rest[k + 2 * terms]));
	}
	if (confidence) *confidence = std::move(weights);
	return scene;
}

void GaussianScene::SavePLY(const std::filesystem::path& path, const std::vector<Color>& dc,
                            const std::vector<double>& confidence, const std::vector<uint8_t>& erased) const
{
	CheckByteOrder();
	if (dc.size() != splats.size() || splats.empty())
		throw std::invalid_argument("Expected one DC color per Gaussian.");
	if (!confidence.empty() && (confidence.size() != splats.size() ||
	    !std::all_of(confidence.begin(), confidence.end(), [](double w) {
		    return std::isfinite(w) && w <= FLT_MAX && float(w) > 0;
	    })))
		throw std::invalid_argument("Expected one positive training confidence per Gaussian.");
	if (!erased.empty() && erased.size() != splats.size())
		throw std::invalid_argument("Expected an erase flag for every splat.");
	const auto remaining = splats.size() - std::count_if(erased.begin(), erased.end(), [](uint8_t x) { return x != 0; });
	if (!remaining) throw std::invalid_argument("Cannot export an empty Gaussian model.");
	const size_t terms = Terms();
	for (const auto& color : dc)
		if (!std::isfinite(glm::length(Vector3d(color))))
			throw std::invalid_argument("Non-finite DC color in PLY export.");
	std::ofstream out(path, std::ios::binary);
	if (!out)
		throw std::runtime_error("Cannot write " + path.string());
	out << "ply\nformat binary_little_endian 1.0\nelement vertex " << remaining << '\n';
	for (const char* prop : {"x", "y", "z", "nx", "ny", "nz"})
		out << "property float " << prop << '\n';
	const auto group = [&](const char* prefix, size_t count) {
		for (size_t k = 0; k < count; ++k)
			out << "property float " << prefix << k << '\n';
	};
	group("f_dc_", 3);
	group("f_rest_", 3 * terms);
	out << "property float opacity\n";
	group("scale_", 3);
	group("rot_", 4);
	out << "property float boundary\nproperty float conductivity\n";
	if (!confidence.empty()) out << "property float pde_confidence\n";
	out << "end_header\n";
	const auto put = [&](float x) { out.write(reinterpret_cast<const char*>(&x), sizeof(x)); };
	for (size_t i = 0; i < splats.size(); ++i)
	{
		// Skip the complete record. SH coefficients and training confidence
		// must follow the surviving original IDs in exactly the same order.
		if (!erased.empty() && erased[i]) continue;
		const auto& g = splats[i];
		for (int c = 0; c < 3; ++c) put(g.center[c]);
		for (int c = 0; c < 3; ++c) put(0);
		for (int c = 0; c < 3; ++c) put(dc[i][c]);
		for (int c = 0; c < 3; ++c)
			for (size_t k = 0; k < terms; ++k)
				put(harmonics[i * terms + k][c]);
		const double a = std::clamp(double(g.opacity), 1e-12, 1 - 1e-12);
		// Float sigmoid saturates near +/- infinity. Preserve the exact
		// learned logit unless a caller has edited the opacity directly.
		const float decoded = float(1 / (1 + std::exp(-double(g.logit))));
		put(decoded == g.opacity ? g.logit : float(std::log(a / (1 - a))));
		for (int c = 0; c < 3; ++c) put(std::log(g.scale[c]));
		put(g.rotation.w); put(g.rotation.x); put(g.rotation.y); put(g.rotation.z);
		put(g.boundary); put(g.conductivity);
		if (!confidence.empty()) put(float(confidence[i]));
	}
	out.close();
	if (!out)
		throw std::runtime_error("Incomplete PLY export " + path.string());
}

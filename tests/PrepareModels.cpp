#include "GaussianCapture.h"
#include "GaussianRenderer.h"
#include "Material.h"
#include "PDEImage.h"
#include "SceneObject.h"
#include <stdexcept>
#include <thread>

// Rebuild the mesh-free demonstration data entirely from checked-in inputs.
// Keep generated files in the build directory until explicitly reviewed.
int main(int argc, char** argv)
try
{
	using namespace GaussianCapture;
	if (argc != 3) throw std::invalid_argument("Pass the source mesh folder and destination folder.");
	const std::filesystem::path source = argv[1], output = argv[2];
	std::filesystem::create_directories(output);
	const unsigned workers = std::max(1u, std::thread::hardware_concurrency());
	const auto texture = Texture::CreateFromFile(source / "plane.png");
	Material paint{&texture};
	for (bool studio : {true, false})
	{
		SceneObject object(Vector3f(0), Vector3f(0), 1);
		object.CreatePrimitivesFromMesh((source / (studio ? "studio/socket.obj" : "plane.obj")).string(), false);
		if (!studio) object.SetMaterial(&paint);
		const auto training = studio ? LoadViews(source / "studio/train.txt") : PlaneViews(object, Split::TRAIN, workers);
		const auto fit = Fit(object, 90000, training, workers);
		std::vector<Color> colors;
		for (const auto& g : fit.scene.splats) colors.push_back(g.dc);
		const auto file = output / (studio ? "studio.ply" : "plane.ply");
		fit.scene.SavePLY(file, colors, fit.confidence);
		std::cout << file << " | " << colors.size() << " splats\n";
		if (studio) continue;

		// Scores always use displayed 8-bit references. Freeze these exact
		// pixels so a comparison needs no ray casting or training images.
		const auto test = PlaneViews(object, Split::TEST, workers);
		for (size_t i = 0; i < test.size(); ++i)
		{
			std::vector<uint32_t> pixels;
			for (const auto& c : test[i].rgb) pixels.push_back(GaussianRenderer::Pack(c));
			PDEImage::SaveBitmap(output / ("plane-" + std::to_string(i) + ".bmp"), SIZE, pixels);
		}
		const auto loaded = LoadPlaneTest(output);
		for (size_t i = 0; i < test.size(); ++i)
			for (size_t k = 0; k < test[i].rgb.size(); ++k)
				if (GaussianRenderer::Pack(test[i].rgb[k]) != GaussianRenderer::Pack(loaded[i].rgb[k]))
					throw std::runtime_error("Stored plane reference differs from the ray-traced pixels.");
	}
	return 0;
}
catch (const std::exception& e)
{
	std::cerr << e.what() << '\n';
	return 1;
}

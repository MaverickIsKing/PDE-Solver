#include "ColorImage.h"
#include "Material.h"
#include "Scene.h"
#include "TestChecks.h"

int main(int argc, char** argv)
try
{
	Check(argc == 2, "Pass the scene mesh directory");
	const std::filesystem::path dir = argv[1];
	// Every sampled cube normal should be perpendicular to its own face.
	{
		Scene scene;
		auto* cube = scene.CreateSceneObject(Vector3f(0), Vector3f(0), 1);
		cube->CreatePrimitivesFromMesh((dir / "cube.obj").string(), false);
		const auto samples = GaussianScene::FromMesh(*cube, 512, 2);
		for (const auto& g : samples.splats)
			Check(std::abs(glm::dot(g.center, g.rotation * Vector3f(0, 0, 1)) - 1) < 1e-5,
			      "A cube corner has a shading normal from a different face");
	}
	for (const std::string mesh : {"spot", "blub"})
	{
		const bool fish = mesh == "blub";
		Scene scene;
		auto* model = scene.CreateSceneObject(Vector3f(0), Vector3f(0), 1);
		model->CreatePrimitivesFromMesh((dir / (fish ? "blub.obj" : "spot_smooth.obj")).string(), false);
		const auto texture = Texture::CreateFromFile(dir / (mesh + "_texture.png"));
		Material material{&texture, fish};
		if (fish)
		{
			// Check the procedural markings in mesh coordinates. The same
			// orange and white pattern should follow the model at any yaw.
			const auto albedo = [&](float z) { return material.GetAlbedo({0.31f, 0, z}, {0.5f, 0.5f}); };
			const auto orange = albedo(0.15f);
			Check(orange.r > 0.95f && orange.g < 0.55f && orange.b < 0.1f, "Missing orange fish color");
			for (float z : {0.4f, -0.23f, -0.75f})
				Check(albedo(z).b > 0.9f, "Missing white fish band");
			Check(albedo(0.52f).r < 0.1f, "Missing dark fish band outline");
		}
		model->SetMaterial(&material);
		const auto splats = GaussianScene::FromMesh(*model, 8192, 3);
		const GaussianCamera camera{fish ? 35.0 : -40.0, 8, 1};
		Check(splats.splats.size() == 8192, "Wrong OBJ sampling budget");
		const PDESolver::Options options{PDESolver::WALK_ON_PROBES, 64, 0.0005, 43};
		auto observed = GaussianDenoise::Observe(splats, 0.16, options.seed);
		const auto solved = GaussianDenoise::Solve(observed, 3, options, 3);
		Check(solved.paths && solved.reused && solved.implicitRMSE < 0.04, "RGB graph solve or reuse failed");
		const auto serial = GaussianDenoise::Solve(observed, 3, options, 1);
		Check(solved.restored == serial.restored, "Color restoration depends on scheduling");

		ColorImage image(splats, solved, true, 160, 3);
		ColorImage::Score total;
		for (int delta : {-60, 60, 0})
		{
			auto pose = camera;
			pose.yaw += delta;
			image.SetCamera(pose);
			const auto& result = image.GetScore();
			Check(result.pixels > 500 && result.pixels < 160 * 160, "Foreground mask is empty or includes background");
			total.Add(result);
		}
		std::cout << mesh << " three-view foreground PSNR " << total.PSNR() << '\n';
		Check(total.restoredSquared < total.inputSquared, "WoP increased synthetic noise in the image");
		Display preview(image.Preview(camera, options, 3));
		const auto before = preview.Draw();
		preview.Execute(Display::Action::Left);
		Check(preview.Draw() != before, "The camera moved but the RGB panels did not");

		const auto original = GaussianDenoise::Observe(splats, 0, options.seed);
		for (size_t i = 0; i < original.splats.size(); ++i)
			Check(original.splats[i].dc == splats.splats[i].dc, "Direct filtering modified the input");
	}
	return 0;
}
catch (const std::exception& e)
{
	std::cerr << e.what() << '\n';
	return 1;
}

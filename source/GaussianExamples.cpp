#include "PDESettings.h"
#include "ColorImage.h"
#include "GaussianImage.h"
#include "GaussianSolver.h"
#include "Material.h"
#include "PDEPreview.h"
#include "Scene.h"
#include <chrono>
#include <stdexcept>

namespace PDEApp
{
void RunRestoration(const Config& c, const GaussianScene& scene, bool interactive)
{
	const auto& options = c.colors;
	std::cout << "CPU Gaussian color restoration WoP | " << scene.splats.size() << " splats | "
	          << options.walks << " walks per probe | seed " << options.seed << " | CPU threads " << c.workers
	          << " | smoothing " << c.Strength() << " | RGB noise " << c.noise << std::endl;
	const auto start = std::chrono::steady_clock::now();
	const auto colors = GaussianDenoise::Solve(GaussianDenoise::Observe(scene, c.noise, options.seed),
	                                          c.Strength(), options, c.workers);
	const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
	std::cout << "Solve time " << seconds << " s | " << colors.active << " active splats | " << colors.probes
	          << " probes | " << colors.paths << " shared RGB paths | " << colors.reused << " reused exits\n"
	          << "RGB RMSE vs implicit solve " << colors.implicitRMSE << '\n';
	ColorImage image(scene, colors, c.noise > 0, c.renderSize, c.workers);
	if (c.noise > 0)
	{
		// Aggregate squared errors and counts, not per-view logarithms.
		// Finish on the user's camera for export and interactive display.
		ColorImage::Score total;
		for (double offset : {-60.0, 60.0, 0.0})
		{
			auto camera = c.camera;
			camera.yaw += offset;
			image.SetCamera(camera);
			total.Add(image.GetScore());
			std::cout << "Yaw " << camera.yaw << " | foreground PSNR " << image.GetScore().PSNR() << '\n';
		}
		std::cout << "Three-view PSNR vs clean render (synthetic noise) " << total.PSNR() << '\n';
	}
	else
	{
		image.SetCamera(c.camera);
		if (image.GetScore().pixels)
			std::cout << "No synthetic noise. RGB change from input " << image.GetScore().RMSE()
			          << " RMSE (no clean reference).\n";
		else
			std::cout << "No synthetic noise. No foreground pixels reached the opacity threshold.\n";
	}
	if (c.saveFiles)
		image.Save(c.out);
	else
		std::cout << "No files saved.\n";
	if (interactive && PDEPreview::Available())
		PDEPreview::Show(image.Preview(c.camera, options, c.workers));
}

void RunGaussian(Config& c, bool interactive)
{
	GaussianScene scene;
	if (c.IsPLY())
		scene = GaussianScene::LoadPLY(c.mesh);
	else
	{
		Scene geometry;
		auto* object = geometry.CreateSceneObject(Vector3f(0), Vector3f(0), 1);
		object->CreatePrimitivesFromMesh(c.mesh.string(), false);
		std::optional<Texture> texture;
		if (!c.texture.empty())
			texture = Texture::CreateFromFile(c.texture);
		Material material{texture ? &*texture : nullptr, c.clownfish};
		object->SetMaterial(&material);
		scene = GaussianScene::FromMesh(*object, c.SplatCount(), c.workers);
	}

	if (c.kind == RESTORE)
	{
		RunRestoration(c, scene, interactive);
		return;
	}
	const bool preview = interactive && PDEPreview::Available();
	const bool graph = c.kind == GAUSSIAN;
	const auto& sampling = c.Sampling();
	const bool wop = sampling.method == PDESolver::WALK_ON_PROBES;
	const std::string name = std::string(graph ? "Gaussian graph heat" : "Gaussian volume") + (wop ? " WoP" : " WoS");
	std::cout << "CPU " << name << " | " << scene.splats.size() << " splats | " << sampling.walks
	          << (wop ? " walks per probe" : " walks per query") << " | seed " << sampling.seed
	          << " | CPU threads " << c.workers << std::endl;
	const auto start = std::chrono::steady_clock::now();
	c.graph.workers = c.workers;
	const auto field = graph ? GaussianSolver::SolveHeat(scene, c.graph, c.source, c.radius, preview) :
	                           GaussianSolver::SolveVolume(scene, c.volume, c.workers, c.variation,
	                                                       c.meshDirectory / "cube.obj");
	const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
	const auto& last = field.frames.back();
	std::cout << "Solve time " << seconds << " s | " << field.active.size() << " active splats | "
	          << field.paths << " paths";
	if (wop)
		std::cout << " | " << field.probes << " probes | " << field.reused << " reused exits";
	std::cout << '\n';
	if (graph)
	{
		const auto p = field.source;
		std::cout << field.edges << " edges | " << c.graph.frames << " frames | t = 0 to " << last.time
		          << " | source " << p.x << ',' << p.y << ',' << p.z << '\n'
		          << "Change in mass-weighted mean: WoP " << field.heatDrift
		          << " | implicit " << field.referenceDrift << '\n'
		          << "Final mass-weighted RMSE vs implicit Euler " << last.rmse;
	}
	else
		std::cout << field.volumeEvents << " volume events | RMSE vs exact " << last.rmse;
	if (wop)
		std::cout << " | launch-only RMSE " << field.startsRMSE;
	std::cout << "\nField range [" << field.low << ", " << field.high << "] | max absolute error "
	          << field.maxError << (graph ? " over all frames\n" : "\n");
	if (!c.saveFiles)
		std::cout << "No files saved.\n";
	if (!c.saveFiles && !preview)
		return;
	GaussianImage image(scene, field, c.renderSize, c.workers);
	image.SetCamera(c.camera);
	if (c.saveFiles)
		image.Save(c.out);
	if (preview)
		PDEPreview::Show(image.Preview(problems[c.kind], c.camera, sampling, c.workers));
}

} // namespace PDEApp

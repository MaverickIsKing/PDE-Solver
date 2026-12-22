#include "PDESettings.h"
#include "ColorImage.h"
#include "ComparisonImage.h"
#include "GaussianImage.h"
#include "GaussianBrush.h"
#include "PDEImage.h"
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

// For both studio examples the reference views are first loaded after
// the fit and both PDE solutions are complete. Neither solver sees them.
void RunComparison(const Config& c, const SceneObject* object, bool interactive)
{
	using namespace GaussianCapture;
	const auto& sampling = c.comparison;
	const bool photos = c.IsStudio();
	std::cout << (photos ? "Studio socket block | real T-LESS photographs" : "Propeller plane | synthetic ray references")
	          << " | no added noise | CPU threads " << c.workers << '\n';
	const auto start = std::chrono::steady_clock::now();
	Model fit;
	std::vector<View> train;
	if (object)
	{
		std::cout << "Fitting colors on " << c.comparisonSplats << " surface samples..." << std::endl;
		train = photos ? LoadViews(c.mesh.parent_path() / "train.txt") : PlaneViews(*object, Split::TRAIN, c.workers);
		if (train.size() != (photos ? 17u : 18u))
			throw std::runtime_error("Incomplete training set. Check the bundled view list.");
		fit = Fit(*object, c.comparisonSplats, train, c.workers);
		std::cout << train.size() << " training views";
	}
	else
	{
		fit = LoadModel(c.FittedModel());
		std::cout << "Mesh-free PLY input";
	}
	const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
	std::cout << " | " << fit.scene.splats.size() << " observed splats | " << seconds << " s to prepare\n"
	          << "Solving screened RGB with PCG and WoP | strength " << c.Strength()
	          << " | " << sampling.walks << (sampling.walks == 1 ? " walk" : " walks") << " per launch probe | " << c.sweeps
	          << " refinement sweeps | seed " << sampling.seed << std::endl;
	const auto colors = GaussianDenoise::Solve(fit.scene, c.Strength(), sampling, c.workers, fit.confidence, c.sweeps);
	std::cout << colors.probes << " launch probes | " << colors.paths << " paths | " << colors.reused << " reused estimates\n"
	          << "Shared graph " << colors.graphSeconds << " s | PCG " << colors.referenceSeconds
	          << " s | WoP " << colors.walkSeconds << " s\n";
	const auto test = photos ? LoadViews(c.mesh.parent_path() / "test.txt") :
	                  object ? PlaneViews(*object, Split::TEST, c.workers) : LoadPlaneTest(c.Models());
	if (test.size() != 6) throw std::runtime_error("Expected six comparison views.");
	for (const auto& view : test)
		for (const auto& input : train)
			if (view.id == input.id)
				throw std::runtime_error("Training and comparison cameras overlap.");
	const ComparisonImage image(fit.scene, colors, test, photos, c.workers);
	image.Print();
	if (c.saveFiles)
		image.Save(c.out);
	else
		std::cout << "No files saved.\n";
	if (interactive && PDEPreview::Available())
		PDEPreview::Show(image.Preview(sampling, c.workers));
}

bool RunEdit(Config& c, bool interactive)
{
	if (!(c.IsStudio() || c.IsPlane() || c.IsPLY()))
		throw std::invalid_argument("Choose 4, 5 or a 3DGS PLY for local editing.");
	std::vector<double> confidence;
	const auto scene = GaussianScene::LoadPLY(c.IsPLY() ? c.mesh : c.FittedModel(), &confidence);
	std::cout << "Local color edit | WoP | " << c.workers << " CPU threads | "
	          << c.brush.walks << " walks per selected splat" << std::endl;
	GaussianBrush editor(scene, confidence, c.workers);
	if (interactive && PDEPreview::Available())
		PDEPreview::Show(editor.Preview(c.camera, c.brush));
	else
	{
		editor.SetCamera(c.camera);
		if (!editor.Paint(c.dab, c.brush))
			throw std::invalid_argument("The brush missed the visible model. Move --brush onto the surface.");
		std::cout << editor.Rows().size() << " of " << editor.Graph().GetNodes().size()
		          << " splats selected | " << editor.LastMilliseconds() << " ms solve\n";
	}
	if (!editor.Changed())
	{
		std::cout << "No edits to save.\n";
		return true;
	}

	// A failed export should leave the session alive for another filename.
	for (;;)
	{
		if (interactive && !AskSave(c)) return false;
		if (!c.saveFiles)
		{
			std::cout << "No files saved.\n";
			return true;
		}
		try
		{
			if (!c.out.parent_path().empty()) fs::create_directories(c.out.parent_path());
			const auto bmp = c.out.string() + ".bmp", ply = c.out.string() + ".ply";
			PDEImage::SaveBitmap(bmp, BrushStroke::SIDE, editor.Edited());
			scene.SavePLY(ply, editor.Colors(), confidence);
			std::cout << "Image    " << fs::absolute(bmp).string() << '\n'
			          << "Splats   " << fs::absolute(ply).string() << '\n';
			return true;
		}
		catch (const std::exception& error)
		{
			if (!interactive) throw;
			std::cout << "Could not save the edit. " << error.what() << '\n';
		}
	}
}

void RunGaussian(Config& c, bool interactive)
{
	GaussianScene scene;
	if (c.kind == COMPARE && c.comparisonSplats == 0)
	{
		RunComparison(c, nullptr, interactive);
		return;
	}
	if (c.IsPLY())
		scene = GaussianScene::LoadPLY(c.mesh);
	else
	{
		Scene geometry;
		auto* object = geometry.CreateSceneObject(Vector3f(0), Vector3f(0), 1);
		object->CreatePrimitivesFromMesh(c.mesh.string(), false);
		if (c.kind == COMPARE && c.IsPlane() && c.sampleTexture.empty())
			throw std::runtime_error("Missing plane.png beside the plane mesh.");
		std::optional<Texture> texture;
		if (!c.texture.empty())
			texture = Texture::CreateFromFile(c.texture);
		Material material{texture ? &*texture : nullptr, c.clownfish};
		object->SetMaterial(&material);
		if (c.kind == COMPARE)
		{
			RunComparison(c, object, interactive);
			return;
		}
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

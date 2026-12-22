#include "GaussianCapture.h"
#include "GaussianRenderer.h"
#include "PDEThreads.h"
#include "Texture.h"
#include <fstream>
#include <set>
#include <sstream>
#include <stdexcept>

GaussianCapture::Model GaussianCapture::LoadModel(const std::filesystem::path& file)
{
	Model model;
	model.scene = GaussianScene::LoadPLY(file, &model.confidence);
	if (model.confidence.empty())
		throw std::runtime_error("Missing training confidence in " + file.string());
	return model;
}

std::vector<GaussianCapture::View> GaussianCapture::LoadViews(const std::filesystem::path& manifest)
{
	std::ifstream file(manifest);
	std::vector<View> views;
	std::set<std::string> names;
	std::string line;
	while (std::getline(file, line))
	{
		std::istringstream row(line);
		View view;
		double fx, fy, cx, cy;
		Matrix3x3d rotation;
		Vector3d translation;
		row >> view.id >> fx >> fy >> cx >> cy;
		for (int i = 0; i < 3; ++i)
			for (int j = 0; j < 3; ++j)
				row >> rotation[j][i]; // T-LESS stores rotation rows, GLM indexes columns first.
		row >> translation.x >> translation.y >> translation.z;
		std::string extra;
		if (!row || (row >> extra) || view.id.size() != 4 || view.id.find_first_not_of("0123456789") != std::string::npos ||
		    !names.insert(view.id).second || views.size() >= 24)
			throw std::runtime_error("Invalid or duplicate studio camera in " + manifest.string());

		// The Canon images were box-filtered by five. Shift the zero-based
		// principal point to the corner convention before scaling.
		view.camera.InitializePhoto(rotation, translation, fx / 5, fy / 5, (cx + 0.5) / 5, (cy + 0.5) / 5);
		const auto photo = Texture::CreateFromFile(manifest.parent_path() / (view.id + ".png"));
		if (photo.Width() != SIZE || photo.Height() != SIZE)
			throw std::runtime_error("Unexpected studio photo dimensions for view " + view.id);
		view.rgb.reserve(SIZE * SIZE);
		for (int y = 0; y < SIZE; ++y)
			for (int x = 0; x < SIZE; ++x)
				view.rgb.push_back(photo.GetPixel(x, y));
		views.push_back(std::move(view));
	}
	if (views.empty() || !file.eof())
		throw std::runtime_error("Missing or incomplete camera list " + manifest.string());
	return views;
}

GaussianCapture::Model GaussianCapture::Fit(const SceneObject& object, size_t count, const std::vector<View>& training, unsigned workers)
{
	if (!workers || training.empty() || training.size() > 24 || !count || count > 100000)
		throw std::invalid_argument("Supply 1-24 training cameras, up to 100000 splats and a positive worker count.");

	Model model;
	auto& scene = model.scene;
	scene = GaussianScene::SampleMesh(object, count);
	// Fine CAD edges benefit from a thinner footprint than a lit OBJ.
	for (auto& g : scene.splats)
		g.scale *= Vector3f(0.84f, 0.84f, 0.4f);
	std::vector<GaussianRenderer> views;
	views.reserve(training.size());
	for (size_t i = 0; i < training.size(); ++i)
		views.emplace_back(scene, SIZE, 1);
	PDEThreads::Run(views.size(), workers, [&](size_t i) {
		views[i].SetProjection(training[i].camera);
	});

	// With fixed ellipses and opacity, front-to-back alpha compositing is
	// linear in RGB. D = diag(A^T 1) bounds A^T A because row sums are <= 1.
	// A projected gradient step with D^-1 fits the colors without rendering
	// to 8-bit or introducing a prior from the graph solver.
	std::vector<Color> rgb(count, Color(0));
	std::vector<std::vector<Vector4f>> updates(views.size());
	std::vector<float> support(count);
	for (int step = 0; step < 10; ++step)
	{
		PDEThreads::Run(views.size(), workers, [&](size_t i) {
			updates[i] = views[i].BackProject(training[i].rgb, rgb);
		});
		PDEThreads::Run(count, workers, [&](size_t i) {
			Vector4f sum(0);
			for (const auto& delta : updates) sum += delta[i]; // Fixed camera order across worker counts.
			support[i] = sum.w;
			if (sum.w > 0) rgb[i] = glm::clamp(rgb[i] + Color(sum) / sum.w, Color(0), Color(1));
		});
	}

	// Interior faces can be completely hidden. Discard unobserved splats
	// once, before constructing any of the three comparison methods.
	double total = 0;
	for (const auto weight : support) total += weight;
	size_t used = 0;
	for (size_t i = 0; i < count; ++i)
		if (support[i] > 0)
		{
			auto& g = scene.splats[used++];
			g = scene.splats[i];
			g.dc = (rgb[i] - Color(0.5f)) / Gaussian::C0;
			// A^T 1 measures how much each splat contributed in the fit.
			// Limit extreme masses so partially hidden splats retain a
			// finite stopping probability and bright faces can still diffuse.
			model.confidence.push_back(std::clamp(support[i] * double(count) / total, 0.03, 10.0));
		}
	if (!used) throw std::runtime_error("The training cameras do not see the studio part.");
	scene.splats.resize(used);
	return model;
}

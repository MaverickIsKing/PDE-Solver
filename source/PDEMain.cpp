#include "PDESettings.h"

namespace PDEApp
{
bool RunSolver(Config& c, bool interactive)
{
	if (interactive && !AskProblem(c))
		return false;
	if (c.kind == EDIT) return RunEdit(c, interactive);
	if (c.GaussianCase())
	{
		if (interactive && (!AskGaussian(c) || !AskSamplingAndSave(c)))
			return false;
		RunGaussian(c, interactive);
		return true;
	}
	return RunMesh(c, interactive);
}
} // namespace PDEApp

int main(int argc, char** argv)
try
{
	using namespace PDEApp;
	Config c;
	const fs::path meshes = "scenes/mesh";
	c.meshDirectory = fs::absolute(argv[0]).parent_path() / meshes;
	if (!fs::is_regular_file(c.meshDirectory / "spot_smooth.obj") && !fs::is_regular_file(c.Models() / "studio.ply"))
		c.meshDirectory = meshes;
	SelectMesh(c, c.meshDirectory / "spot_smooth.obj");

	if (argc > 1)
	{
		if (ParseArguments(c, argc, argv))
			RunSolver(c, false);
		return 0;
	}

	// The interactive quick start opens the local brush. Mesh scripts
	// retain their original Spot default.
	if (fs::is_regular_file(c.Models() / "plane.ply"))
	{
		SelectMesh(c, c.meshDirectory / "plane.obj");
		c.kind = EDIT;
	}
	std::cout << "PDESolver | CPU\n"
	          << "Press Enter to accept the setting in brackets. Type Q at any prompt to quit.\n"
	          << "Working directory: " << fs::current_path().string() << '\n';
	for (;;)
	{
		// Only a successful solve should replace the previous defaults.
		Config next = c;
		if (!AskMesh(next))
			break;
		try
		{
			if (!RunSolver(next, true))
				break;
			c = next;
		}
		catch (const std::exception& error)
		{
			std::cout << "Could not complete the solve. " << error.what() << '\n';
			continue;
		}
		if (!AskYesNo("\nSet up another solve with these values as defaults?").value_or(false))
			break;
	}
	return 0;
}
catch (const std::exception& e)
{
	std::cerr << "PDESolver: " << e.what() << '\n';
	return 1;
}

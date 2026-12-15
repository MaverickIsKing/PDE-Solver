#include "Renderer.h"
#include <exception>

int main(int argc, char** argv) try
{
	// Use the original Cornell box from any build directory, or pass another scene XML.
	const char* filepath = argc > 1 ? argv[1] : MAVERICK_SCENE_DIR "/scene19_2.xml";
	Renderer renderer(1920, 1080, 3, 8, 100, filepath);
	renderer.Run();
	return 0;
}
catch (const std::exception& error)
{
	std::cerr << "MaverickRenderer: " << error.what() << '\n';
	return 1;
}

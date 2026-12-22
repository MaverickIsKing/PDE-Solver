Propeller plane

Original sport aircraft built for PDE-Solver. The nose points along +Z,
the wings span X, and +Y is up. The OBJ contains independent parts with
smooth normals and constant UV coordinates into the 13-color plane.png
palette. Keep the palette beside the OBJ.

Model 5 opens the local brush on plane.ply. Choose case 11 for the camera
comparison with six 8-bit reference images from the bundled models.zip.
The prepare_models target in the verify build traces the original triangles,
generates 18 training views, fits colors and saves the test views. They
use separate cameras with a regular 2 x 2 subpixel grid. This scene is
synthetic. For measurements against real photos use mesh 4.

The separate parts form a rendering surface. Use a closed domain such
as the bundled cube for volumetric boundary problems.

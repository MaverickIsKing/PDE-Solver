Propeller plane

Original sport aircraft built for PDE-Solver. The nose points along +Z,
the wings span X, and +Y is up. The OBJ contains independent parts with
smooth normals and constant UV coordinates into the 13-color plane.png
palette. Keep the palette beside the OBJ.

Use mesh 5 and case 11 for the comparison. The default loads plane.ply
and six 8-bit reference images from the bundled models.zip. The offline
prepare_models target uses the CPU to trace the original triangles,
generate 18 training views, fit colors and save the test views. They
use separate cameras with a regular 2 x 2 subpixel grid. This scene is
synthetic. For measurements against real photos use mesh 4.

The separate parts form a rendering surface. Use a closed domain such
as the bundled cube for volumetric boundary problems.

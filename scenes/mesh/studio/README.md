# Socket block • T-LESS object 07

These are real Canon IXUS 950 IS photographs and the matching CAD geometry
from [T-LESS](https://cmp.felk.cvut.cz/t-less/), version 2. The images,
camera data and mesh are distributed under
[Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/).
The dataset authors have no involvement in this experiment.

T. Hodaň, P. Haluza, Š. Obdržálek, J. Matas, M. Lourakis and X. Zabulis.
[T-LESS: An RGB-D Dataset for 6D Pose Estimation of Texture-less Objects](https://arxiv.org/abs/1701.05498).
IEEE Winter Conference on Applications of Computer Vision, 2017.

## Adaptations for this example

The [source archive index](https://cmp.felk.cvut.cz/t-less/download.html)
lists the Canon training shots for object 07 and the CAD models. The local
files contain the entire subset needed to run this example offline.

- `socket.obj` uses the vertex positions in millimetres and triangle indices
  from `models_cad/obj_07.ply`. The solver uses geometric face normals.
- Each numbered PNG contains the corresponding 1900 × 1900 JPEG reduced
  to 380 × 380. Each RGB channel is the nearest integer to the average of
  one non-overlapping 5 × 5 block of decoded samples. The black background,
  shading and camera artifacts are part of the measurements.
- Each manifest row gives the frame ID, original `fx fy cx cy`, the nine
  entries of `cam_R_m2c` in row order and `cam_t_m2c` in millimetres.
  Projection uses the calibrated object-to-camera transform. Pixel centers
  in the renderer are half-integers.
- The split here is local to this project. All images were drawn from
  T-LESS's isolated-object training sequence. `train.txt` selects 17 views
  for the color fit. `validation.txt` holds three separate development
  views for checking modeling choices. `test.txt` selects six unseen
  views for the reported comparison. Only training views enter the fit
  and the visibility weights. The normal run never reads validation images.

The bundled `studio.ply` in [models.zip](../../models.zip) is a derived
model built locally from the attributed CAD geometry and 17 training
photographs. It contains fitted colors, geometry and training confidence.
The original dataset supplies no trained Gaussian model. Scores evaluate
new views with known geometry and poses. Choose model **4** for local editing
or type **11** at the next prompt for the camera comparison. The CMake
**verify** build includes `prepare_models` to rebuild it offline.

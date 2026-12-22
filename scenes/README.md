# Gaussian models

The build extracts two ready-to-edit PLY files from `models.zip`. Both store anisotropic Gaussians, fitted DC colors, material weights and training confidence. Neither requires an OBJ file, a GPU, a model download or a training step to reproduce the experiments.

## Plane

An original model made for this project. Its colors were fitted from synthetic views. This example is a controlled scene, not a photograph.

## Studio socket block

The studio model adapts object 07 from [T-LESS version 2](https://cmp.felk.cvut.cz/t-less/), distributed under [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/). Credit goes to T. Hodaň, P. Haluza, Š. Obdržálek, J. Matas, M. Lourakis and X. Zabulis, [T-LESS: An RGB-D Dataset for 6D Pose Estimation of Texture-less Objects](https://arxiv.org/abs/1701.05498), WACV 2017.

The project sampled the supplied CAD geometry and fitted Gaussian colors using 17 calibrated Canon IXUS 950 IS photographs reduced to 380 × 380. These are [T-LESS training images and CAD data](https://cmp.felk.cvut.cz/t-less/download.html). The fitted PLY is a project adaptation. The dataset authors do not endorse the experiment. Retain attribution when distributing an edited version.

The earlier fitting tools, source models and exact view selections are preserved in Git commit `0e93ac8`. The current study starts at the fitted PLYs.

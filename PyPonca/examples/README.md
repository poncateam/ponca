# PyPonca examples

This folder contains several examples targeting Python developers and demonstrating various usages of the library.

## Requirements
All examples require `pyponca` and `numpy`. Depending on the script you want to run, install the corresponding third-party packages:

```bash
# Core dependencies (minimal CLI scripts)
pip install numpy trimesh

# CUDA example (minimal_cli_APSS_cuda_projection.py)
pip install torch

# Visualization & notebook dependencies
pip install matplotlib polyscope jupyter
```

## Jupyter notebook
Two notebooks demonstrate how to build comprehensive workflows using PyPonca:
- `demo_2dfit.ipynb` use interactive widgets to display scalar fields fitted on a 2d point cloud using different approaches and at different scales
- `demo_normal_and_curvature.ipynb` demonstrates how to:
  1. Load a point cloud using `trimesh`
  2. Estimate normals using `CovariancePlaneFit`
  3. Compute non-oriented algebraic point set surfaces, and extract:
      - the smoothed point cloud
      - the smoothed normals (unoriented)
      - point-wise attributes:
          - distance between the input and projected points
          - mean curvature estimated using the Growing Least Squares (GLS) approach
  4. Save the modified point cloud as a `.ply` file that can be opened with standard software (MeshLab or CloudCompare).

## Minimal CLI scripts
Four scripts demonstrate simple command-line tools:
- `minimal_cli_COV_normalEstimation.py`: takes a point cloud without normals as input, and computes unoriented normals using Principal Component Analysis (PCA).
- `minimal_cli_principal_curvatures.py`: takes an oriented point cloud or mesh as input, and computes principal curvatures (`k1`, `k2`, and `kmean`) using the Algebraic Shape Operator (ASO).
- `minimal_cli_APSS_projection.py`: takes an oriented point cloud or mesh as input, and projects the geometry onto the reconstructed Algebraic Point Set Surface (APSS).
- `minimal_cli_APSS_cuda_projection.py`: same as `minimal_cli_APSS_projection.py`, with every fit running on a CUDA device. It shows how to send the KD-tree to the GPU with `toDevice`, and gets the results back as PyTorch tensors. Requires `torch`, a CUDA device, and PyPonca compiled with CUDA support.

## Advanced scripts
These scripts demonstrate more complete workflows:
- `compute_curvature.py`: estimates differential geometry quantities (projection, mean curvature, principal curvatures, and principal directions) on an oriented 3D point cloud, and compares two fitting methods (GLS and ASO):
    1. Generate a synthetic ellipsoid point cloud with analytical normals and curvatures.
    2. Sweep neighborhood radii to find the scale minimizing mean curvature error.
    3. Evaluate GLS and ASO accuracy at the optimal radius, export results to CSV, and display interactive 2D/3D comparison plots.
- `display_curvatures.py`: integrates `pyponca` inside an interactive 3D application (`polyscope`) to compute and visualize differential geometry quantities in real time as the neighborhood scale changes.

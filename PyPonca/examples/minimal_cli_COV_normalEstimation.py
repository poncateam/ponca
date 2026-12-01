"""
Minimal CLI Example: PCA Normal Estimation with PyPonca
=======================================================

Loads an unoriented .ply point cloud, estimates local tangent plane normals via
weighted Principal Component Analysis (PCA) in PyPonca, and exports an oriented
.ply file ready for downstream surface reconstruction or curvature estimation.

Usage:
    python compute_pca_normals.py unoriented_cloud.ply 0.05 oriented_cloud.ply

Requirements:
    pip install numpy trimesh
"""

import argparse
import os
import numpy as np
import pyponca
import trimesh


def compute_pca_normals(pos, scale):
    """Estimate unoriented unit normals via weighted local PCA in PyPonca."""
    # PointCloud without normals (positions only)
    tree = pyponca.KDTree(pyponca.PointCloud(pos))

    fit = pyponca.CovariancePlaneFit()
    fit.setNeighborFilter(pos, np.array([scale]), pyponca.Filters.SMOOTH_WEIGHT)
    fit.addComputation(pyponca.Computation.PRIMITIVE_GRADIENT)

    normals = np.from_dlpack(fit.compute(tree).results[0])

    # Normalize and replace isolated points (NaN) with default +Z normal
    norms = np.linalg.norm(normals, axis=1, keepdims=True)
    valid = (norms[:, 0] > 1e-12) & np.all(np.isfinite(normals), axis=1)
    unit_normals = np.zeros_like(pos)
    unit_normals[:, 2] = 1.0
    unit_normals[valid] = normals[valid] / norms[valid]
    return unit_normals


def load_ply_positions(filepath):
    """Load vertex/point positions and optional faces from a .ply file."""
    if not filepath.lower().endswith(".ply"):
        raise ValueError("Only .ply files are supported.")

    geom = trimesh.load(filepath, process=False)
    pos = np.asarray(geom.vertices, dtype=np.float64)
    faces = np.asarray(geom.faces, dtype=np.int32) if hasattr(geom, "faces") and len(geom.faces) > 0 else None

    valid = np.all(np.isfinite(pos), axis=1)
    if not np.all(valid):
        remap = np.full(len(pos), -1, dtype=np.int32)
        remap[valid] = np.arange(np.sum(valid), dtype=np.int32)
        pos = pos[valid]
        if faces is not None:
            faces = remap[faces]
            faces = faces[np.all(faces >= 0, axis=1)]

    return np.ascontiguousarray(pos), faces


def export_oriented_ply(filepath, pos, normals, faces=None):
    """Write a binary little-endian .ply file with positions, normals, and optional faces."""
    v_dtype = np.dtype([
        ("x", "<f4"), ("y", "<f4"), ("z", "<f4"),
        ("nx", "<f4"), ("ny", "<f4"), ("nz", "<f4"),
    ])
    v_data = np.empty(len(pos), dtype=v_dtype)
    v_data["x"], v_data["y"], v_data["z"] = pos[:, 0], pos[:, 1], pos[:, 2]
    v_data["nx"], v_data["ny"], v_data["nz"] = normals[:, 0], normals[:, 1], normals[:, 2]

    has_faces = faces is not None and len(faces) > 0
    face_header = (
        f"element face {len(faces)}\n"
        "property list uchar int vertex_indices\n"
    ) if has_faces else ""

    header = (
        "ply\n"
        "format binary_little_endian 1.0\n"
        f"element vertex {len(pos)}\n"
        "property float x\nproperty float y\nproperty float z\n"
        "property float nx\nproperty float ny\nproperty float nz\n"
        f"{face_header}"
        "end_header\n"
    ).encode("ascii")

    with open(filepath, "wb") as f:
        f.write(header)
        v_data.tofile(f)
        if has_faces:
            f_dtype = np.dtype([("count", "u1"), ("idx", "<i4", (3,))])
            f_data = np.empty(len(faces), dtype=f_dtype)
            f_data["count"] = 3
            f_data["idx"] = faces
            f_data.tofile(f)


def main():
    parser = argparse.ArgumentParser(description="Estimate PCA normals on a .ply point cloud.")
    parser.add_argument("input_ply", help="Input .ply file")
    parser.add_argument("scale", type=float, help="Neighborhood support radius")
    parser.add_argument("output_ply", help="Output oriented .ply file path")
    args = parser.parse_args()

    pos, faces = load_ply_positions(args.input_ply)
    normals = compute_pca_normals(pos, args.scale)
    export_oriented_ply(args.output_ply, pos, normals, faces=faces)

    face_info = f", {len(faces)} faces" if faces is not None else ""
    print(f"Estimated PCA normals for {len(pos)} points{face_info} (scale={args.scale}) -> {os.path.abspath(args.output_ply)}")


if __name__ == "__main__":
    main()


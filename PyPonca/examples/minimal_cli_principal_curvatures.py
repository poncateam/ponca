"""
Minimal CLI Example: Principal Curvatures with PyPonca
======================================================

Loads an oriented .ply mesh or point cloud, computes principal curvatures (k1, k2)
and mean curvature using PyPonca's Algebraic Shape Operator (ASO), and saves the
enriched geometry (preserving faces if present) as a .ply file.

Usage:
    python compute_principal_curvatures.py input.ply 0.05 output.ply

Requirements:
    pip install numpy trimesh
"""

import argparse
import os
import numpy as np
import pyponca
import trimesh


def compute_principal_curvatures(pos, normals, scale):
    """Build a Ponca KDTree and compute principal curvatures (k1, k2) via ASO."""
    tree = pyponca.KDTree(pyponca.PointCloud(pos, normals))

    fit = pyponca.ASO()
    fit.setNeighborFilter(pos, np.array([scale]), pyponca.Filters.SMOOTH_WEIGHT)
    fit.addComputation(pyponca.Computation.PRINCIPAL_CURVATURE)

    curv = np.from_dlpack(fit.compute(tree).results[0])
    k2_min, k1_max = curv[:, 0], curv[:, 1]
    kmean = 0.5 * (k1_max + k2_min)
    return k1_max, k2_min, kmean


def load_oriented_ply(filepath):
    """Load positions, unit normals, and optional faces from an oriented .ply file."""
    if not filepath.lower().endswith(".ply"):
        raise ValueError("Only .ply files are supported.")

    geom = trimesh.load(filepath, process=False)
    pos = np.asarray(geom.vertices, dtype=np.float64)
    faces = np.asarray(geom.faces, dtype=np.int32) if hasattr(geom, "faces") and len(geom.faces) > 0 else None

    normals = None
    # 1. Mesh with faces -> face-averaged vertex normals
    if faces is not None and hasattr(geom, "vertex_normals") and len(geom.vertex_normals) == len(pos):
        normals = np.asarray(geom.vertex_normals, dtype=np.float64)
    # 2. PointCloud where trimesh populated .normals
    elif hasattr(geom, "normals") and geom.normals is not None and len(geom.normals) == len(pos):
        normals = np.asarray(geom.normals, dtype=np.float64)
    # 3. PointCloud where trimesh kept raw PLY vertex properties (nx, ny, nz) in metadata
    elif "_ply_raw" in geom.metadata:
        v_raw = geom.metadata["_ply_raw"].get("vertex", {}).get("data", None)
        if v_raw is not None and all(k in v_raw.dtype.names for k in ("nx", "ny", "nz")):
            normals = np.column_stack((v_raw["nx"], v_raw["ny"], v_raw["nz"])).astype(np.float64)

    if normals is None:
        raise ValueError(f"'{filepath}' does not contain point/vertex normals (nx, ny, nz).")

    norms = np.linalg.norm(normals, axis=1, keepdims=True)
    valid = (norms[:, 0] > 1e-12) & np.all(np.isfinite(pos), axis=1)

    if not np.all(valid):
        remap = np.full(len(pos), -1, dtype=np.int32)
        remap[valid] = np.arange(np.sum(valid), dtype=np.int32)
        pos, normals = pos[valid], normals[valid] / norms[valid]
        if faces is not None:
            faces = remap[faces]
            faces = faces[np.all(faces >= 0, axis=1)]
    else:
        normals = normals / norms

    return np.ascontiguousarray(pos), np.ascontiguousarray(normals), faces



def export_ply_with_curvatures(filepath, pos, normals, k1, k2, kmean, faces=None):
    """Write a binary little-endian .ply file with normals, curvature fields, and optional faces."""
    v_dtype = np.dtype([
        ("x", "<f4"), ("y", "<f4"), ("z", "<f4"),
        ("nx", "<f4"), ("ny", "<f4"), ("nz", "<f4"),
        ("k1", "<f4"), ("k2", "<f4"), ("mean_curvature", "<f4"),
    ])
    v_data = np.empty(len(pos), dtype=v_dtype)
    v_data["x"], v_data["y"], v_data["z"] = pos[:, 0], pos[:, 1], pos[:, 2]
    v_data["nx"], v_data["ny"], v_data["nz"] = normals[:, 0], normals[:, 1], normals[:, 2]
    v_data["k1"], v_data["k2"], v_data["mean_curvature"] = k1, k2, kmean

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
        "property float k1\nproperty float k2\nproperty float mean_curvature\n"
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
    parser = argparse.ArgumentParser(description="Compute principal curvatures on an oriented .ply file.")
    parser.add_argument("input_ply", help="Input .ply file with normals")
    parser.add_argument("scale", type=float, help="Neighborhood support radius")
    parser.add_argument("output_ply", help="Output .ply file path")
    args = parser.parse_args()

    pos, normals, faces = load_oriented_ply(args.input_ply)
    k1, k2, kmean = compute_principal_curvatures(pos, normals, args.scale)
    export_ply_with_curvatures(args.output_ply, pos, normals, k1, k2, kmean, faces=faces)

    face_info = f", {len(faces)} faces" if faces is not None else ""
    print(f"Saved {len(pos)} vertices{face_info} (scale={args.scale}) -> {os.path.abspath(args.output_ply)}")


if __name__ == "__main__":
    main()


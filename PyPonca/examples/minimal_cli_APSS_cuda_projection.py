"""
Minimal CLI Example: APSS Surface Projection on a CUDA device with PyPonca
=========================================================================

Loads an oriented .ply mesh or point cloud, projects vertices/points onto the
local algebraic sphere (APSS) at a given neighborhood scale, updates surface
normals via GLS, and saves the smoothed geometry as a .ply file.

Usage:
    python project_apss.py input.ply 0.05 projected.ply

Requirements:
    pip install numpy trimesh torch
    PyPonca compiled with CUDA support, and a CUDA device.
"""

import argparse
import os
import sys
import numpy as np
import pyponca
import torch
import trimesh


def check_cuda():
    """Exit with a message if APSS can not run on a CUDA device."""
    if not torch.cuda.is_available():
        sys.exit("No CUDA device available to PyTorch.")
    if not pyponca.WithCuda:
        sys.exit("PyPonca is compiled without CUDA support.")
    if not pyponca.APSS.isCudaAvailable:
        sys.exit("APSS can not run on CUDA devices with this build of PyPonca.")


def project_apss_cuda(pos, normals, scale):
    """Project points onto the local APSS surface and estimate updated normals, on a CUDA device."""
    # KD-trees are built on the CPU, then sent (with their points) to the device of pos_gpu
    tree = pyponca.KDTree(pyponca.PointCloud(pos, normals))
    # toDevice need device which is infered through another tensor
    pos_gpu = torch.from_numpy(pos).cuda()
    gpu_tree = tree.toDevice(pos_gpu)

    # Same API as on the CPU, with CUDA arrays. The scalar radius is stored on the device of pos_gpu
    fit = pyponca.APSS()
    fit.setNeighborFilter(pos_gpu, scale, pyponca.Filters.SMOOTH_WEIGHT)
    fit.addComputation(pyponca.Computation.PROJECTION, pos_gpu)
    fit.addComputation(pyponca.Computation.GLS)

    # Results are PyTorch tensors stored on the GPU: copy them back to NumPy arrays
    proj, gls = [r.cpu().numpy() for r in fit.compute(gpu_tree).results]

    # Fall back to original positions/normals for isolated points (NaN)
    valid = np.all(np.isfinite(proj), axis=1) & np.all(np.isfinite(gls[:, 2:5]), axis=1)
    proj_pos = np.where(valid[:, None], proj, pos)
    proj_normals = np.where(valid[:, None], gls[:, 2:5], normals)
    proj_dist = np.linalg.norm(proj_pos - pos, axis=1)

    return proj_pos, proj_normals, proj_dist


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




def export_projected_ply(filepath, pos, normals, proj_dist, faces=None):
    """Write a binary little-endian .ply file with projected positions, normals, and distance."""
    v_dtype = np.dtype([
        ("x", "<f4"), ("y", "<f4"), ("z", "<f4"),
        ("nx", "<f4"), ("ny", "<f4"), ("nz", "<f4"),
        ("projection_distance", "<f4"),
    ])
    v_data = np.empty(len(pos), dtype=v_dtype)
    v_data["x"], v_data["y"], v_data["z"] = pos[:, 0], pos[:, 1], pos[:, 2]
    v_data["nx"], v_data["ny"], v_data["nz"] = normals[:, 0], normals[:, 1], normals[:, 2]
    v_data["projection_distance"] = proj_dist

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
        "property float projection_distance\n"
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
    parser = argparse.ArgumentParser(description="Project an oriented .ply file onto its local APSS surface.")
    parser.add_argument("input_ply", help="Input .ply file with normals")
    parser.add_argument("scale", type=float, help="Neighborhood support radius")
    parser.add_argument("output_ply", help="Output .ply file path")
    args = parser.parse_args()

    check_cuda()
    pos, normals, faces = load_oriented_ply(args.input_ply)
    proj_pos, proj_normals, proj_dist = project_apss_cuda(pos, normals, args.scale)
    export_projected_ply(args.output_ply, proj_pos, proj_normals, proj_dist, faces=faces)

    face_info = f", {len(faces)} faces" if faces is not None else ""
    print(f"Projected {len(pos)} vertices{face_info} (scale={args.scale}) -> {os.path.abspath(args.output_ply)}")


if __name__ == "__main__":
    main()


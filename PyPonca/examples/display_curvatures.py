"""
Interactive Curvature & Projection Explorer with PyPonca and Polyscope
======================================================================

This example demonstrates how to integrate `pyponca` inside an interactive 3D
application (`polyscope`) to compute and visualize differential geometry
quantities in real time as the neighborhood scale changes:
  - APSS Projection (`PROJECTION`): moves vertices/points onto the fitted surface.
  - GLS (`GLS`): estimates mean curvature (`kappa`) and surface normals (`eta`).
  - ASO (`PRINCIPAL_CURVATURE`): estimates principal curvatures (`k_min`, `k_max`).

Usage:
  Run the script and either drag-and-drop a 3D file onto the Polyscope window
  or paste its path in the UI panel:
      python display_curvatures.py

Requirements:
  - pyponca
  - polyscope
  - numpy
  - trimesh

  Install external dependencies via:
      pip install polyscope numpy trimesh

Where to look for PyPonca usage:
  1. `PoncaCurvatureApp._set_geometry()` -> Wrapping oriented positions/normals into
     a `pyponca.PointCloud` and building a `pyponca.KDTree` spatial index once per model.
  2. `PoncaCurvatureApp.compute_and_update()` -> Configuring `pyponca.ASO`, setting a
     radius filter (`Filters.SMOOTH_WEIGHT`), registering multiple computations in a
     single pass, and reading results back into NumPy via `np.from_dlpack()`.

Input conventions:
  - Meshes (.ply, .obj, .off, .stl): vertex normals are computed by averaging
    adjacent face normals via `trimesh`.
  - Point clouds (.ply, .xyz): must already provide per-point normals; unoriented
    point clouds are rejected.
"""

import os
import time
import numpy as np
import pyponca
import polyscope as ps
import polyscope.imgui as psim
import trimesh


def _log(tag, msg):
    """Print an immediate timestamped status message to the console."""
    print(f"[{time.strftime('%H:%M:%S')}][{tag}] {msg}", flush=True)


class PoncaCurvatureApp:
    def __init__(self):
        self.pos = None
        self.normals = None
        self.faces = None
        self.tree = None
        self.diag = 1.0
        self.radius_ratio = 0.05
        self.model_name = "Synthetic Ellipsoid"
        self.path_input = ""
        self.error_msg = ""

        self.ps_struct = None
        self.has_mesh = False

    def load_default_ellipsoid(self, n_points=8000):
        """Generate a default oriented ellipsoid point cloud."""
        _log("Init", f"Generating synthetic ellipsoid ({n_points} pts)...")
        rng = np.random.default_rng(42)
        scaling = np.array([0.5, 1.0, 1.2])
        pos = rng.normal(size=(n_points, 3))
        pos = (pos / np.linalg.norm(pos, axis=1, keepdims=True)) * scaling
        normals = pos / (scaling ** 2)
        normals /= np.linalg.norm(normals, axis=1, keepdims=True)
        self._set_geometry(pos, normals, None, "Synthetic Ellipsoid")

    def load_file(self, filepath):
        """Load a mesh (face-averaged normals) or an oriented point cloud."""
        if isinstance(filepath, (list, tuple)):
            filepath = filepath[0] if filepath else ""

        clean_path = os.path.expanduser(str(filepath).strip().strip('"').strip("'"))
        if not clean_path:
            return

        self.path_input = clean_path
        t0 = time.perf_counter()
        _log("Load", f"Reading '{clean_path}'...")

        try:
            if not os.path.isfile(clean_path):
                raise FileNotFoundError(f"File not found: {clean_path}")

            geom = trimesh.load(clean_path, process=False)
            if isinstance(geom, trimesh.Scene):
                _log("Load", f"Scene detected ({len(geom.geometry)} sub-geometries), merging...")
                geom = trimesh.util.concatenate(tuple(geom.geometry.values()))

            pos = np.asarray(geom.vertices, dtype=float)
            faces = None

            if isinstance(geom, trimesh.Trimesh) and len(geom.faces) > 0:
                _log("Load", f"Mesh detected ({len(pos)} vertices, {len(geom.faces)} faces). Computing vertex normals...")
                normals = np.asarray(geom.vertex_normals, dtype=float)
                faces = np.asarray(geom.faces, dtype=np.int32)
            elif hasattr(geom, "normals") and geom.normals is not None and len(geom.normals) == len(pos):
                _log("Load", f"Oriented point cloud detected ({len(pos)} points).")
                normals = np.asarray(geom.normals, dtype=float)
            else:
                raise ValueError("Point cloud rejected: missing per-point normals.")

            norms = np.linalg.norm(normals, axis=1, keepdims=True)
            valid = (norms[:, 0] > 1e-12) & np.all(np.isfinite(pos), axis=1)
            if not np.any(valid):
                raise ValueError("File contains no valid points with non-zero normals.")

            n_invalid = int(len(pos) - np.sum(valid))
            if n_invalid > 0:
                _log("Load", f"Filtered out {n_invalid} degenerate points/vertices.")
                remap = np.full(len(pos), -1, dtype=np.int32)
                remap[valid] = np.arange(np.sum(valid), dtype=np.int32)
                pos, normals = pos[valid], normals[valid] / norms[valid]
                if faces is not None:
                    faces = remap[faces]
                    faces = faces[np.all(faces >= 0, axis=1)]
            else:
                normals = normals / norms

            _log("Load", f"File ready in {time.perf_counter() - t0:.2f}s.")
            self.error_msg = ""
            self._set_geometry(pos, normals, faces, os.path.basename(clean_path))

        except Exception as exc:
            self.error_msg = f"Load error: {exc}"
            _log("Error", self.error_msg)


    def _set_geometry(self, pos, normals, faces, name):
        """Build the Ponca KDTree and register a single projected structure in Polyscope."""
        self.pos = np.ascontiguousarray(pos, dtype=np.float64)
        self.normals = np.ascontiguousarray(normals, dtype=np.float64)
        self.faces = faces
        self.has_mesh = self.faces is not None and len(self.faces) > 0
        self.model_name = name
        self.diag = float(np.linalg.norm(np.ptp(self.pos, axis=0)))

        t0 = time.perf_counter()
        _log("Ponca", f"Building KDTree for {len(self.pos)} points...")
        self.tree = pyponca.KDTree(pyponca.PointCloud(self.pos, self.normals))
        _log("Ponca", f"KDTree built in {time.perf_counter() - t0:.2f}s.")

        t1 = time.perf_counter()
        _log("Polyscope", "Registering 3D structure...")
        ps.remove_all_structures()

        if self.has_mesh:
            self.ps_struct = ps.register_surface_mesh("Projected Mesh", self.pos, self.faces, enabled=True)
        else:
            self.ps_struct = ps.register_point_cloud("Projected Cloud", self.pos, radius=0.004, enabled=True)

        self.ps_struct.add_vector_quantity("Input Normals", self.normals, enabled=False)
        ps.reset_camera_to_home_view()
        _log("Polyscope", f"Structure registered in {time.perf_counter() - t1:.2f}s.")

        self.compute_and_update(preserve_state=False)

    def compute_and_update(self, preserve_state=True):
        """Run APSS projection, GLS, and ASO principal curvature estimation.

        Unpacks Ponca DLPack buffers:
          - `proj`: (N, 3) projected positions onto the local algebraic surface.
          - `gls`: (N, 5) array `[tau, kappa, eta_x, eta_y, eta_z]` (mean curvature & normal).
          - `curv`: (N, 8) array where `curv[:, 0]` is `k_min` and `curv[:, 1]` is `k_max`.
        """
        if self.tree is None:
            return

        radius = self.radius_ratio * self.diag
        t0 = time.perf_counter()
        _log("Ponca", f"Computing GLS + ASO + Projection (radius = {radius:.5f})...")

        # --- PyPonca Configuration & Execution ---
        fit = pyponca.ASO()
        fit.setNeighborFilter(self.pos, np.array([radius]), pyponca.Filters.SMOOTH_WEIGHT)
        fit.addComputation(pyponca.Computation.PROJECTION, self.pos)
        fit.addComputation(pyponca.Computation.GLS)
        fit.addComputation(pyponca.Computation.PRINCIPAL_CURVATURE)

        proj, gls, curv = [np.from_dlpack(r) for r in fit.compute(self.tree).results]
        # -------------------------------------------

        kappa_gls = gls[:, 1]
        eta_gls = np.nan_to_num(gls[:, 2:5])
        k_min, k_max = curv[:, 0], curv[:, 1]
        kmean_aso = 0.5 * (k_min + k_max)

        n_nan = int(np.sum(~np.isfinite(kappa_gls)))
        nan_note = f" ({n_nan} isolated points -> NaN)" if n_nan > 0 else ""
        _log("Ponca", f"Computation done in {time.perf_counter() - t0:.2f}s{nan_note}.")

        # Update geometry positions with APSS projected coordinates
        proj_clean = np.where(np.isfinite(proj), proj, self.pos)
        if self.has_mesh:
            self.ps_struct.update_vertex_positions(proj_clean)
        else:
            self.ps_struct.update_point_positions(proj_clean)

        # Attach GLS estimated normals (eta) while preserving UI toggle state
        self.ps_struct.add_vector_quantity(
            "GLS Normals (eta)", eta_gls, vectortype="standard", enabled=None if preserve_state else False
        )

        # Attach scalar curvatures while preserving UI state (selection, cmap, vminmax)
        scalars = [
            ("GLS Mean Curvature", kappa_gls, "viridis", True),
            ("ASO Mean Curvature", kmean_aso, "viridis", False),
            ("ASO k1 (max)",       k_max,     "plasma",  False),
            ("ASO k2 (min)",       k_min,     "plasma",  False),
        ]
        for name, values, cmap, default_on in scalars:
            self.ps_struct.add_scalar_quantity(
                name,
                np.nan_to_num(values),
                cmap=None if preserve_state else cmap,
                vminmax=None,
                enabled=None if preserve_state else default_on,
            )

    def ui_callback(self):
        """ImGui panel drawn inside the Polyscope window."""
        kind = f"{len(self.faces)} faces" if self.has_mesh else "point cloud"
        psim.TextUnformatted(f"Model: {self.model_name} ({len(self.pos)} pts, {kind})")
        psim.TextDisabled("Tip: Drag & drop a .ply/.obj/.stl/.xyz file onto the window")

        psim.PushItemWidth(220)
        submitted, self.path_input = psim.InputText(
            "##filepath", self.path_input, psim.ImGuiInputTextFlags_EnterReturnsTrue
        )
        psim.PopItemWidth()
        psim.SameLine()
        if psim.Button("Load") or submitted:
            self.load_file(self.path_input)

        if self.error_msg:
            psim.TextColored((0.95, 0.3, 0.3, 1.0), self.error_msg)

        psim.Separator()
        scale_changed, self.radius_ratio = psim.SliderFloat(
            "Scale (% bbox diag)", self.radius_ratio, v_min=0.005, v_max=0.25, format="%.3f"
        )
        psim.TextUnformatted(f"World radius: {self.radius_ratio * self.diag:.5f}")

        if scale_changed:
            self.compute_and_update(preserve_state=True)


def main():
    ps.init()
    ps.set_program_name("PyPonca - Interactive Curvature Explorer")
    ps.set_up_dir("z_up")

    app = PoncaCurvatureApp()
    app.load_default_ellipsoid()

    ps.set_user_callback(app.ui_callback)
    ps.set_files_dropped_callback(lambda files: app.load_file(files[0]) if files else None)
    ps.show()


if __name__ == "__main__":
    main()

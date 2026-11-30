"""
Curvature Estimation & Principal Directions with PyPonca (GLS vs ASO)
=====================================================================

This example demonstrates how to use `pyponca` to estimate differential geometry
quantities (projection, mean curvature, principal curvatures, and principal
directions) on an oriented 3D point cloud, and compare two fitting methods:
  - GLS (Growing Least Squares): estimates mean curvature directly (`kappa`).
  - ASO (Algebraic Shape Operator): estimates principal curvatures (`k1`, `k2`)
    and their associated principal directions (`dir1`, `dir2`).

Requirements:
  - pyponca
  - numpy
  - matplotlib

  Install external dependencies via:
      pip install numpy matplotlib

Where to look for PyPonca usage:
  1. `main()` -> Building a `pyponca.PointCloud` and indexing it with `pyponca.KDTree`.
  2. `estimate_curvatures_ponca()` -> Setting up `pyponca.ASO`, configuring the
     neighborhood filter, registering computations, and converting results via DLPack.

Pipeline overview:
  1. Generate a synthetic ellipsoid point cloud with analytical normals and curvatures.
  2. Sweep neighborhood radii to find the scale minimizing mean curvature error.
  3. Evaluate GLS and ASO accuracy at the optimal radius, export results to CSV,
     and display interactive 2D/3D comparison plots.
"""

import numpy as np
import pyponca
import matplotlib.pyplot as plt


def estimate_curvatures_ponca(tree, queries, radius=0.2):
    """Run APSS projection, GLS, and ASO principal curvature/direction estimation.

    Args:
        tree (pyponca.KDTree): Spatial index built from an oriented point cloud.
        queries (np.ndarray): (M, 3) array of 3D query positions.
        radius (float): Neighborhood support radius for smooth weighting.

    Returns:
        tuple: (projection, gls, kappa_est, kmean_est, k1_est, k2_est, dir1, dir2)
    """
    fit = pyponca.ASO()
    fit.setNeighborFilter(queries, np.array([radius]), pyponca.Filters.SMOOTH_WEIGHT)
    fit.addComputation(pyponca.Computation.PROJECTION, queries)
    fit.addComputation(pyponca.Computation.GLS)
    fit.addComputation(pyponca.Computation.PRINCIPAL_CURVATURE)

    # Convert Ponca output buffers to NumPy arrays without copying via DLPack
    proj, gls, curv = [np.from_dlpack(r) for r in fit.compute(tree).results]

    # PRINCIPAL_CURVATURE returns (k_min, k_max) followed by their 3D directions
    k1_est, k2_est = curv[:, 1], curv[:, 0]
    dir1 = curv[:, 5:8]   # Direction of k_max (k1)
    dir2 = curv[:, 2:5]   # Direction of k_min (k2)
    
    return proj, gls, gls[:, 1], 0.5 * (k1_est + k2_est), k1_est, k2_est, dir1, dir2


def generate_ellipsoid_point_cloud(num_points=10000, scaling=(0.5, 1.0, 1.2), seed=42):
    rng = np.random.default_rng(seed)
    scaling = np.asarray(scaling, dtype=float)
    pos = rng.normal(size=(num_points, 3))
    pos = (pos / np.linalg.norm(pos, axis=1, keepdims=True)) * scaling
    normals = pos / (scaling ** 2)
    normals /= np.linalg.norm(normals, axis=1, keepdims=True)
    return pos, normals


def compute_exact_curvatures(pts, scaling):
    a, b, c = scaling
    x, y, z = pts[:, 0], pts[:, 1], pts[:, 2]
    grad_sq = (x / a**2)**2 + (y / b**2)**2 + (z / c**2)**2
    H = (a**2 + b**2 + c**2 - (x**2 + y**2 + z**2)) / (2 * (a * b * c)**2 * (grad_sq ** 1.5))
    K = 1.0 / ((a * b * c)**2 * (grad_sq ** 2))
    disc = np.sqrt(np.maximum(0.0, H**2 - K))
    return H, K, H + disc, H - disc


def evaluate_errors(H_exact, kappa_est, kmean_est):
    valid = np.isfinite(kappa_est) & np.isfinite(kmean_est)
    if not np.any(valid):
        nan_arr = np.full_like(H_exact, np.nan)
        return nan_arr, nan_arr, {"gls_mae": np.nan, "gls_mre": np.nan, "kmean_mae": np.nan, "kmean_mre": np.nan}

    err_kappa = np.abs(kappa_est - np.sign(np.nanmedian(kappa_est)) * H_exact)
    err_kmean = np.abs(kmean_est - H_exact)
    stats = {
        "gls_mae": np.mean(err_kappa[valid]),
        "gls_mre": np.median(err_kappa[valid] / H_exact[valid]) * 100.0,
        "kmean_mae": np.mean(err_kmean[valid]),
        "kmean_mre": np.median(err_kmean[valid] / H_exact[valid]) * 100.0,
    }
    return err_kappa, err_kmean, stats


def evaluate_principal_errors(k1_exact, k2_exact, K_exact, k1_est, k2_est):
    valid = np.isfinite(k1_est) & np.isfinite(k2_est)
    err_k1 = np.abs(k1_est - k1_exact)
    err_k2 = np.abs(k2_est - k2_exact)
    err_K  = np.abs(k1_est * k2_est - K_exact)

    stats = {
        "k1_mae": np.mean(err_k1[valid]), "k1_mre": np.median(err_k1[valid] / k1_exact[valid]) * 100.0,
        "k2_mae": np.mean(err_k2[valid]), "k2_mre": np.median(err_k2[valid] / k2_exact[valid]) * 100.0,
        "K_mae":  np.mean(err_K[valid]),  "K_mre":  np.median(err_K[valid]  / K_exact[valid])  * 100.0,
    }
    return err_k1, err_k2, stats

def analyze_radius_sensitivity(tree, queries, H_exact, radii_list):
    res = {k: [] for k in ("gls_mae", "gls_mre", "kmean_mae", "kmean_mre")}
    for r in radii_list:
        _, _, kappa, kmean, _, _, _, _ = estimate_curvatures_ponca(tree, queries, radius=r)
        _, _, st = evaluate_errors(H_exact, kappa, kmean)
        for k in res:
            res[k].append(st[k])
    res = {k: np.asarray(v) for k, v in res.items()}
    res["radii"] = np.asarray(radii_list)
    res["combined_mae"] = 0.5 * (res["gls_mae"] + res["kmean_mae"])
    res["best_idx"] = int(np.nanargmin(res["combined_mae"]))
    res["best_radius"] = float(res["radii"][res["best_idx"]])
    return res


def log_summary(study, stats_opt, stats_aso, csv_name):
    best_r = study["best_radius"]
    sep = "=" * 66
    print(f"\n{sep}\n RADIUS SENSITIVITY STUDY (PONCA)\n{sep}")
    print(f" Tested range          : [{study['radii'][0]:.3f} -> {study['radii'][-1]:.3f}] ({len(study['radii'])} values)")
    print(f" Optimal radius        : {best_r:.4f} (combined MAE = {study['combined_mae'][study['best_idx']]:.5f})")
    print(f"{'-'*66}\n {'Estimator':<28} | {'MAE (abs.)':<13} | {'MRE (med. %)'}\n{'-'*66}")
    for name, mae, mre in [
        ("GLS - Mean curvature (kappa)", stats_opt["gls_mae"],   stats_opt["gls_mre"]),
        ("ASO - Mean curvature (kmean)", stats_opt["kmean_mae"], stats_opt["kmean_mre"]),
        ("ASO - Principal curv. k1",     stats_aso["k1_mae"],    stats_aso["k1_mre"]),
        ("ASO - Principal curv. k2",     stats_aso["k2_mae"],    stats_aso["k2_mre"]),
        ("ASO - Gaussian curv. (K)",     stats_aso["K_mae"],     stats_aso["K_mre"]),
    ]:
        print(f" {name:<28} | {mae:<13.5f} | {mre:.2f} %")
    print(f"{sep}\n CSV exported (r = {best_r:.4f}) -> {csv_name}\n{sep}\n")


def export_results_csv(filename, queries, gls, kmean_est, k1_est, k2_est):
    data = np.hstack((queries, gls, kmean_est[:, None], k1_est[:, None], k2_est[:, None]))
    np.savetxt(filename, data, delimiter=",", fmt="%.6f",
               header="x,y,z,tau,kappa,eta_x,eta_y,eta_z,meanCurv,k1,k2", comments="")


def _plot_3d_grid(proj, scaling, window_title, suptitle, panels):
    fig = plt.figure(figsize=(14, 11))
    fig.canvas.manager.set_window_title(window_title)
    fig.suptitle(suptitle, fontsize=14, fontweight="bold")
    axes = []
    for idx, vals, cmap, vmin, vmax, title, label in panels:
        ax = fig.add_subplot(idx, projection="3d")
        sc = ax.scatter(proj[:, 0], proj[:, 1], proj[:, 2], c=vals, cmap=cmap, vmin=vmin, vmax=vmax, s=20)
        ax.set_title(title); ax.set_box_aspect(scaling)
        fig.colorbar(sc, ax=ax, shrink=0.6, label=label)
        axes.append(ax)

    def on_move(event):
        if event.inaxes in axes:
            src = event.inaxes
            for ax in axes:
                if ax is not src:
                    ax.view_init(elev=src.elev, azim=src.azim, roll=src.roll)
                    ax.set_xlim3d(src.get_xlim3d()); ax.set_ylim3d(src.get_ylim3d()); ax.set_zlim3d(src.get_zlim3d())
            fig.canvas.draw_idle()

    fig.canvas.mpl_connect("motion_notify_event", on_move)
    plt.tight_layout()


def plot_principal_directions(proj, scaling, kmean, dir1, dir2, window_title):
    if dir1 is None or dir2 is None:
        return
    fig = plt.figure(figsize=(11, 9))
    fig.canvas.manager.set_window_title(window_title)
    ax = fig.add_subplot(111, projection="3d")
    sc = ax.scatter(proj[:, 0], proj[:, 1], proj[:, 2], c=kmean, cmap="viridis", s=14, alpha=0.5)
    fig.colorbar(sc, ax=ax, shrink=0.6, label="ASO Mean Curvature (kmean)")

    step = max(1, len(proj) // 500)
    pts, d1, d2 = proj[::step], dir1[::step], dir2[::step]
    scale = 0.08
    for vecs, color, lbl in [(d1, "crimson", "dir1 (k1 max)"), (d2, "royalblue", "dir2 (k2 min)")]:
        ax.quiver(pts[:, 0] - 0.5 * scale * vecs[:, 0],
                  pts[:, 1] - 0.5 * scale * vecs[:, 1],
                  pts[:, 2] - 0.5 * scale * vecs[:, 2],
                  vecs[:, 0], vecs[:, 1], vecs[:, 2],
                  length=scale, normalize=True, color=color, arrow_length_ratio=0.0, lw=1.4, label=lbl)

    ax.set_title("ASO Principal Curvature Directions (Cross-Field)")
    ax.set_box_aspect(scaling); ax.legend()
    plt.tight_layout()


def plot_all_figures(study, proj, scaling, kappa, err_k, kmean, err_km, k1, err_k1, k2, err_k2, dir1, dir2):
    r, best_r = study["radii"], study["best_radius"]

    # 3D windows created first so the radius sensitivity window opens in the foreground
    kappa_al = kappa * np.sign(np.nanmedian(kappa))
    vc = (min(np.nanmin(kappa_al), np.nanmin(kmean)), max(np.nanmax(kappa_al), np.nanmax(kmean)))
    ve = (min(np.nanmin(err_k), np.nanmin(err_km)), max(np.nanmax(err_k), np.nanmax(err_km)))
    _plot_3d_grid(proj, scaling, "2. Mean Curvature: GLS vs ASO",
                  f"Mean Curvature: GLS vs ASO (r = {best_r:.4f})", [
        (221, kappa_al, "viridis", *vc, "GLS: Estimated Curvature (kappa)", "Curvature"),
        (222, err_k,    "magma",   *ve, "GLS: Absolute Error |kappa - H|", "Error"),
        (223, kmean,    "viridis", *vc, "ASO: Mean Curvature (kmean)", "Curvature"),
        (224, err_km,   "magma",   *ve, "ASO: Absolute Error |kmean - H|", "Error"),
    ])

    vk = (min(np.nanmin(k1), np.nanmin(k2)), max(np.nanmax(k1), np.nanmax(k2)))
    vep = (min(np.nanmin(err_k1), np.nanmin(err_k2)), max(np.nanmax(err_k1), np.nanmax(err_k2)))
    _plot_3d_grid(proj, scaling, "3. ASO Principal Curvatures",
                  f"ASO: Principal Curvatures k1 and k2 (r = {best_r:.4f})", [
        (221, k1,     "plasma", *vk,  "ASO: Max Principal Curvature (k1)", "k1"),
        (222, err_k1, "magma",  *vep, "ASO: Absolute Error |k1 - k1_exact|", "Error"),
        (223, k2,     "plasma", *vk,  "ASO: Min Principal Curvature (k2)", "k2"),
        (224, err_k2, "magma",  *vep, "ASO: Absolute Error |k2 - k2_exact|", "Error"),
    ])

    plot_principal_directions(proj, scaling, kmean, dir1, dir2, "4. ASO Principal Directions")

    # Radius sensitivity window (foreground)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5))
    fig.canvas.manager.set_window_title("1. Radius Sensitivity Analysis")
    for ax, y_gls, y_aso, ylabel, title in [
        (ax1, study["gls_mae"], study["kmean_mae"], "Mean Absolute Error |Est - H|", "MAE vs Neighborhood Radius"),
        (ax2, study["gls_mre"], study["kmean_mre"], "Median Relative Error (%)", "MRE vs Neighborhood Radius"),
    ]:
        ax.plot(r, y_gls, "o-", label="GLS (kappa)", lw=1.8)
        ax.plot(r, y_aso, "s--", label="ASO (kmean)", lw=1.8)
        if ax is ax1:
            ax.plot(r, study["combined_mae"], "^:", color="k", label="Combined Mean", lw=2)
        ax.axvline(best_r, color="crimson", ls="-.", lw=1.5, label=f"Optimal ({best_r:.3f})")
        ax.set(title=title, xlabel="Neighborhood Radius", ylabel=ylabel)
        ax.grid(True, ls=":", alpha=0.7); ax.legend()
    plt.tight_layout()
    plt.show()


def main():
    scaling = np.array([0.5, 1.0, 1.2])
    pos, normals = generate_ellipsoid_point_cloud(num_points=10000, scaling=scaling)
    tree = pyponca.KDTree(pyponca.PointCloud(pos, normals))

    queries = pos[::5]
    H_ex, K_ex, k1_ex, k2_ex = compute_exact_curvatures(queries, scaling)

    study = analyze_radius_sensitivity(tree, queries, H_ex, np.linspace(0.05, 0.50, 20))
    proj, gls, kappa, kmean, k1, k2, dir1, dir2 = estimate_curvatures_ponca(
        tree, queries, radius=study["best_radius"]
    )

    err_k, err_km, stats_opt = evaluate_errors(H_ex, kappa, kmean)
    err_k1, err_k2, stats_aso = evaluate_principal_errors(k1_ex, k2_ex, K_ex, k1, k2)

    export_results_csv("compute_curvature_output.csv", queries, gls, kmean, k1, k2)
    log_summary(study, stats_opt, stats_aso, "compute_curvature_output.csv")
    plot_all_figures(study, proj, scaling, kappa, err_k, kmean, err_km, k1, err_k1, k2, err_k2, dir1, dir2)


if __name__ == "__main__":
    main()

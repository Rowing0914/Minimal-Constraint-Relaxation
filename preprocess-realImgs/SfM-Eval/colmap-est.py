#!/usr/bin/env python3
"""
Minimal pycolmap runner for Dal Cin et al. §4.3-style experiments.

Variants:
- COLMAPguess                 : no --K_txt, --k_ba off (K fixed implicitly)
- COLMAPguess + K-BA          : no --K_txt, --k_ba on
- COLMAPfguv0                 : --K_txt path/to/K_est.txt, --k_ba off
- COLMAPfguv0 + K-BA          : --K_txt path/to/K_est.txt, --k_ba on
- COLMAPgt + K-BA (oracle)    : --K_txt path/to/K_gt.txt, --k_ba on
"""

import os
import argparse
import sqlite3
import numpy as np
import pandas as pd
import pycolmap


# -------------------- utilities --------------------
def camera_matrix_from_colmap(cam):
    p = cam.params
    if cam.model in ("SIMPLE_PINHOLE", "SIMPLE_RADIAL", "RADIAL"):
        f, cx, cy = p[0], p[1], p[2]; fx = fy = f
    elif cam.model in ("PINHOLE", "OPENCV", "OPENCV_FISHEYE", "OPENCV_FISHEYE5"):
        fx, fy, cx, cy = p[0], p[1], p[2], p[3]
    else:
        # fallback best-effort
        if len(p) >= 4:
            fx, fy, cx, cy = p[0], p[1], p[2], p[3]
        else:
            fx = fy = p[0]; cx, cy = p[1], p[2]
    return np.array([[fx, 0, cx],
                     [0, fy, cy],
                     [0,  0,  1]], dtype=float)


def model_complete(model_dir):
    req = ["cameras.bin", "images.bin", "points3D.bin"]
    return all(os.path.isfile(os.path.join(model_dir, r)) for r in req)


def find_existing_model(sparse_root):
    if not os.path.isdir(sparse_root):
        return None
    subs = sorted([d for d in os.listdir(sparse_root) if d.isdigit()], key=int)
    for d in reversed(subs):
        cand = os.path.join(sparse_root, d)
        if model_complete(cand):
            return cand
    if model_complete(sparse_root):
        return sparse_root
    return None


def db_counts(db_path):
    if not os.path.isfile(db_path):
        return 0, 0
    con = sqlite3.connect(db_path)
    cur = con.cursor()
    try:
        try:
            cur.execute("SELECT COUNT(*) FROM keypoints")
            n_kp = cur.fetchone()[0]
        except sqlite3.OperationalError:
            n_kp = 0
        try:
            cur.execute("SELECT COUNT(*) FROM two_view_geometries")
            n_pairs = cur.fetchone()[0]
        except sqlite3.OperationalError:
            n_pairs = 0
    finally:
        con.close()
    return n_kp, n_pairs


def read_K_from_txt(spec):
    """
    spec can be:
      - path to CSV with columns [sum_mpe, fx_best, fy_best, cx_best, cy_best]
      - path to txt file containing 3x3 K or "fx fy cx cy" etc.
      - literal string "[fx, fy, cx, cy]" or "fx fy cx cy"
    """
    # Case 1: CSV file → pick row with min sum_mpe, use *_best cols
    if os.path.isfile(spec) and spec.lower().endswith(".csv"):
        df = pd.read_csv(spec)
        for c in ["sum_mpe", "fx_best", "fy_best", "cx_best", "cy_best"]:
            if c not in df.columns:
                raise ValueError(f"CSV {spec} missing required column '{c}'")
        best_idx = df["sum_mpe"].idxmin()
        row = df.loc[best_idx]
        fx = float(row["fx_best"])
        fy = float(row["fy_best"])
        cx = float(row["cx_best"])
        cy = float(row["cy_best"])
        return fx, fy, cx, cy

    # Case 2: txt file or literal string
    if os.path.isfile(spec):
        with open(spec, "r") as f:
            txt = f.read()
    else:
        # Treat spec itself as the content
        txt = spec

    txt = txt.strip().replace(",", " ").replace("[", " ").replace("]", " ")
    vals = [float(x) for x in txt.split() if x]

    if len(vals) == 9:
        K = np.array(vals, dtype=float).reshape(3, 3)
        fx, fy, cx, cy = K[0, 0], K[1, 1], K[0, 2], K[1, 2]
    elif len(vals) >= 4:
        fx, fy, cx, cy = vals[0], vals[1], vals[2], vals[3]
    else:
        raise ValueError(f"Unrecognised K format in {spec} (need CSV or 3x3 or fx fy cx cy)")
    return float(fx), float(fy), float(cx), float(cy)


def delta_fg_uv(fx, fy, cx, cy, fgt, ggt, ugt, vgt):
    dfg = 0.5 * (abs(fx - fgt)/max(1e-12, fgt) + abs(fy - ggt)/max(1e-12, ggt))
    duv = 0.5 * (abs(cx - ugt)/max(1e-12, ugt) + abs(cy - vgt)/max(1e-12, vgt))
    return dfg, duv


def extract_final_camera(recon):
    # Assumes SINGLE shared camera; if multiple, picks the first.
    cams = list(recon.cameras.values())
    if not cams:
        raise RuntimeError("No camera in reconstruction.")
    cam = cams[0]
    K = camera_matrix_from_colmap(cam)
    return cam, K


# -------------------- main --------------------
def main(args):
    # Resolve image path
    if os.path.isdir(os.path.join(args.img_dir, "images")):
        images = os.path.join(args.img_dir, "images")
        img_root = args.img_dir
    else:
        images = args.img_dir
        img_root = os.path.dirname(os.path.normpath(args.img_dir))

    # Choose project_root (where COLMAP files go)
    if args.colmap_dir is not None:
        project_root = args.colmap_dir
    else:
        project_root = img_root

    os.makedirs(project_root, exist_ok=True)

    database = os.path.join(project_root, "database.db")
    sparse   = os.path.join(project_root, "sparse")
    os.makedirs(sparse, exist_ok=True)

    # Clean if forced
    if args.force:
        if os.path.exists(database):
            os.remove(database)
        if os.path.isdir(sparse):
            for root, _, files in os.walk(sparse):
                for f in files:
                    os.remove(os.path.join(root, f))

    # Prepare options
    camera_mode = pycolmap.CameraMode.SINGLE if args.single_camera else pycolmap.CameraMode.AUTO
    camera_model = "PINHOLE" if args.K_txt else "SIMPLE_RADIAL"

    # Always have a valid ImageReaderOptions
    reader_opts = pycolmap.ImageReaderOptions()

    inc_opts = pycolmap.IncrementalPipelineOptions()
    if args.K_txt:
        fx, fy, cx, cy = read_K_from_txt(args.K_txt)
        print(f"[INFO] Using initial K from {args.K_txt}: fx={fx}, fy={fy}, cx={cx}, cy={cy}")
        reader_opts.camera_model  = "PINHOLE"
        reader_opts.camera_params = f"{fx},{fy},{cx},{cy}"

    # BA flags (same whether K_txt or guess)
    inc_opts.ba_refine_focal_length    = bool(args.k_ba)
    inc_opts.ba_refine_principal_point = bool(args.k_ba)
    inc_opts.ba_refine_extra_params    = False

    # Reuse DB if present
    n_kp, n_pairs = (0, 0) if args.force else db_counts(database)

    # 1) Features
    if n_kp > 0 and not args.force:
        print(f"Skipping feature extraction (found {n_kp} keypoints).")
    else:
        print("Extracting features …")
        pycolmap.extract_features(
            database_path=database,
            image_path=images,
            camera_mode=camera_mode,
            camera_model=camera_model,
            reader_options=reader_opts
        )

    # 2) Matching
    if n_pairs > 0 and not args.force:
        print(f"Skipping matching (found {n_pairs} matched pairs).")
    else:
        print("Matching images (exhaustive) …")
        pycolmap.match_exhaustive(database_path=database)

    # 3) Mapping
    print("Running incremental mapping …")
    maps = pycolmap.incremental_mapping(
        database_path=database,
        image_path=images,
        output_path=sparse,
        options=inc_opts
    )
    if not maps:
        raise RuntimeError("No reconstruction produced.")

    model_dir = find_existing_model(sparse) or sparse
    print(f"Using model at: {model_dir}")

    recon = pycolmap.Reconstruction(model_dir)
    cam, K_final = extract_final_camera(recon)
    fx_f, fy_f, cx_f, cy_f = K_final[0, 0], K_final[1, 1], K_final[0, 2], K_final[1, 2]

    # Print final K and some reconstruction stats
    print("\n=== Final Intrinsics (resulting K) ===")
    print(f"fx={fx_f:.6f}, fy={fy_f:.6f}, cx={cx_f:.6f}, cy={cy_f:.6f}")
    print(f"Registered views: {len(recon.images)} | 3D points: {len(recon.points3D)}")

    # If GT K is provided, compute Δfg / Δuv (Table 3 style)
    dfg = duv = None
    if args.gt_K:
        fgt, ggt, ugt, vgt = read_K_from_txt(args.gt_K)
        dfg, duv = delta_fg_uv(fx_f, fy_f, cx_f, cy_f, fgt, ggt, ugt, vgt)
        print("\n=== Intrinsic Errors vs GT (Table 3) ===")
        print(f"Δfg = {dfg:.6e}")
        print(f"Δuv = {duv:.6e}")

    # Log metrics to a text file inside the COLMAP project dir
    log_path = os.path.join(project_root, "colmap_metrics.txt")
    with open(log_path, "w") as f:
        f.write("Final intrinsics (K_est):\n")
        f.write(f"  fx = {fx_f:.6f}\n")
        f.write(f"  fy = {fy_f:.6f}\n")
        f.write(f"  cx = {cx_f:.6f}\n")
        f.write(f"  cy = {cy_f:.6f}\n")
        f.write("\nReconstruction stats:\n")
        f.write(f"  registered_views = {len(recon.images)}\n")
        f.write(f"  num_points3D     = {len(recon.points3D)}\n")
        if dfg is not None and duv is not None:
            f.write("\nErrors vs GT (if gt_K provided):\n")
            f.write(f"  Δfg = {dfg:.6e}\n")
            f.write(f"  Δuv = {duv:.6e}\n")
    print(f"\n[LOG] Wrote metrics to: {log_path}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser("Run pycolmap with optional initial K and optional K-BA")
    ap.add_argument("--img_dir", type=str, required=True,
                    help="Path to project root (contains images/) OR the images/ folder itself.")
    ap.add_argument("--colmap_dir", type=str, default=None,
                    help="Directory where database.db and sparse/ are stored (COLMAP project dir). "
                         "If omitted, uses img_dir's parent as before.")
    ap.add_argument("--K_txt", type=str, default=None,
                    help=("Initial K. Can be: "
                          "CSV path with sum_mpe/fx_best/fy_best/cx_best/cy_best, "
                          "txt file with 3x3 K or 'fx fy cx cy', "
                          "or a literal like '[fx, fy, cx, cy]'. "
                          "If omitted → COLMAP guess."))
    ap.add_argument("--k_ba", action="store_true",
                    help="Enable BA refinement of intrinsics (f,g,pp).")
    ap.add_argument("--gt_K", type=str, default=None,
                    help="Ground-truth K file or literal (same formats as --K_txt, but typically txt).")
    ap.add_argument("--single_camera", action="store_true", default=True,
                    help="Use one shared camera for all images (recommended).")
    ap.add_argument("--force", action="store_true",
                    help="Rebuild even if DB / sparse model exists.")
    args = ap.parse_args()
    main(args)

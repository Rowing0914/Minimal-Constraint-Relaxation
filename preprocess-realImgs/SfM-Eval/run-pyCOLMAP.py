#!/usr/bin/env python3
"""
Run a minimal COLMAP reconstruction using pycolmap
and save GT (3D points, R, t, K) for >3 views.

Safeguards:
- If sparse/<idx>/ has cameras.bin/images.bin/points3D.bin, skip SfM (unless --force).
- If database.db already has features/matches, skip those steps (unless --force).

If --K_txt is given, use dataset GT intrinsics (single shared camera)
and keep intrinsics fixed during BA.
"""

import os
import argparse
import sqlite3
import numpy as np
import pycolmap


# ---------- utilities ----------
def camera_matrix_from_colmap(cam):
    model = cam.model
    p = cam.params
    if model in ("SIMPLE_PINHOLE", "SIMPLE_RADIAL", "RADIAL"):
        f, cx, cy = p[0], p[1], p[2]; fx = fy = f
    elif model in ("PINHOLE", "OPENCV", "OPENCV_FISHEYE"):
        fx, fy, cx, cy = p[0], p[1], p[2], p[3]
    else:
        if len(p) >= 4: fx, fy, cx, cy = p[0], p[1], p[2], p[3]
        else:           fx = fy = p[0]; cx, cy = p[1], p[2]
    return np.array([[fx, 0, cx],
                     [0, fy, cy],
                     [0,  0,  1]], dtype=float)


def qvec_to_rotmat(q):
    q = np.asarray(q, dtype=float); q /= np.linalg.norm(q)
    qw, qx, qy, qz = q
    xx, yy, zz = qx*qx, qy*qy, qz*qz
    xy, xz, yz = qx*qy, qx*qz, qy*qz
    wx, wy, wz = qw*qx, qw*qy, qw*qz
    return np.array([
        [1 - 2*(yy + zz), 2*(xy - wz),     2*(xz + wy)],
        [2*(xy + wz),     1 - 2*(xx + zz), 2*(yz - wx)],
        [2*(xz - wy),     2*(yz + wx),     1 - 2*(xx + yy)]
    ], dtype=float)


def model_complete(model_dir):
    req = ["cameras.bin", "images.bin", "points3D.bin"]
    return all(os.path.isfile(os.path.join(model_dir, r)) for r in req)


def find_existing_model(sparse_root):
    if not os.path.isdir(sparse_root): return None
    subs = sorted([d for d in os.listdir(sparse_root) if d.isdigit()], key=int)
    for d in reversed(subs):
        cand = os.path.join(sparse_root, d)
        if model_complete(cand): return cand
    if model_complete(sparse_root): return sparse_root
    return None


def db_counts(db_path):
    if not os.path.isfile(db_path): return 0, 0
    con = sqlite3.connect(db_path); cur = con.cursor()
    try:
        try: cur.execute("SELECT COUNT(*) FROM keypoints"); n_kp = cur.fetchone()[0]
        except sqlite3.OperationalError: n_kp = 0
        try: cur.execute("SELECT COUNT(*) FROM two_view_geometries"); n_pairs = cur.fetchone()[0]
        except sqlite3.OperationalError: n_pairs = 0
    finally:
        con.close()
    return n_kp, n_pairs


def pose_world_to_cam(im):
    if hasattr(im, "cam_from_world"):
        cfw = im.cam_from_world() if callable(im.cam_from_world) else im.cam_from_world
        Rcw = np.asarray(cfw.rotation.matrix(), dtype=float)
        tcw = np.asarray(cfw.translation, dtype=float).reshape(3,)
        return Rcw, tcw
    if hasattr(im, "qvec") and hasattr(im, "tvec"):
        return qvec_to_rotmat(im.qvec), np.asarray(im.tvec).reshape(3,)
    if hasattr(im, "rotmat"):
        Rcw = np.asarray(im.rotmat(), dtype=float)
        tv = im.tvec if not callable(getattr(im, "tvec", None)) else im.tvec()
        return Rcw, np.asarray(tv).reshape(3,)
    raise AttributeError("Unsupported pycolmap Image pose API")


def read_K_txt(path):
    txt = open(path, "r").read().strip().replace(",", " ")
    vals = [float(x) for x in txt.split()]
    if len(vals) == 9:
        K = np.array(vals).reshape(3, 3); fx, fy, cx, cy = K[0,0], K[1,1], K[0,2], K[1,2]
    elif len(vals) >= 4:
        fx, fy, cx, cy = vals[0], vals[1], vals[2], vals[3]
    else:
        raise ValueError(f"Unrecognised K format in {path}")
    return fx, fy, cx, cy


def export_gt(recon, out_file):
    Ks, Rs_cw, ts_cw, Cs_w = {}, {}, {}, {}
    for _, im in sorted(recon.images.items()):
        cam = recon.cameras[im.camera_id]
        K = camera_matrix_from_colmap(cam)
        Rcw, tcw = pose_world_to_cam(im)
        C = -Rcw.T @ tcw
        Ks[im.name] = K; Rs_cw[im.name] = Rcw; ts_cw[im.name] = tcw; Cs_w[im.name] = C
    points3D = (np.vstack([pt.xyz for pt in recon.points3D.values()])
                if recon.points3D else np.zeros((0, 3)))
    np.savez_compressed(out_file, points3D=points3D, Ks=Ks,
                        Rs_cw=Rs_cw, ts_cw=ts_cw, Cs_w=Cs_w)
    print(f"Registered views: {len(recon.images)}")
    print(f"3D points: {points3D.shape[0]}")
    print(f"✅ Saved outputs to {out_file}")


# ---------- main ----------
def main(args):
    # Accept either the project root or the images/ folder itself
    # If user passed .../images, use it; else append /images
    if os.path.isdir(os.path.join(args.img_dir, "images")):
        images = os.path.join(args.img_dir, "images")
        project_root = args.img_dir
    else:
        # probably already pointing at images/
        images = args.img_dir
        project_root = os.path.dirname(os.path.normpath(args.img_dir))

    database = os.path.join(project_root, "database.db")
    sparse   = os.path.join(project_root, "sparse")
    os.makedirs(sparse, exist_ok=True)
    out_file = os.path.join(project_root, "colmap_sparse_gt.npz")

    existing = find_existing_model(sparse)
    if existing and not args.force:
        print(f"ℹ️ Found existing model in {existing}. Skipping SfM.")
        recon = pycolmap.Reconstruction(existing); export_gt(recon, out_file); return
    elif existing and args.force:
        print("⚠️ --force given: ignoring existing sparse model and rebuilding.")

    if args.force:
        if os.path.exists(database): os.remove(database)
        for root, dirs, files in os.walk(sparse):
            for f in files: os.remove(os.path.join(root, f))

    n_kp, n_pairs = (0, 0) if args.force else db_counts(database)

    # --- K_txt → ImageReaderOptions + SINGLE camera mode ---
    reader_opts = None
    camera_mode = pycolmap.CameraMode.AUTO
    camera_model = "SIMPLE_RADIAL"
    inc_opts = None

    if args.K_txt:
        fx, fy, cx, cy = read_K_txt(args.K_txt)
        reader_opts = pycolmap.ImageReaderOptions()
        reader_opts.camera_model  = "PINHOLE"
        reader_opts.camera_params = f"{fx},{fy},{cx},{cy}"
        camera_mode  = pycolmap.CameraMode.SINGLE   # one shared camera
        camera_model = "PINHOLE"

        # Correct: use IncrementalPipelineOptions and set BA refine flags at top-level
        inc_opts = pycolmap.IncrementalPipelineOptions()
        inc_opts.ba_refine_focal_length    = False
        inc_opts.ba_refine_principal_point = False
        inc_opts.ba_refine_extra_params    = False

    # 1) Features
    if n_kp > 0:
        print(f"Skipping feature extraction (found {n_kp} keypoints).")
    else:
        print("Extracting features…")
        pycolmap.extract_features(
            database_path=database,
            image_path=images,
            camera_mode=camera_mode,
            camera_model=camera_model,
            reader_options=reader_opts  # may be None
        )

    # 2) Matching
    if n_pairs > 0:
        print(f"Skipping matching (found {n_pairs} matched pairs).")
    else:
        print("Matching images (exhaustive)…")
        pycolmap.match_exhaustive(database_path=database)

    # 3) Mapping
    print("Running incremental mapping…")
    if inc_opts is not None:
        maps = pycolmap.incremental_mapping(
            database_path=database,
            image_path=images,
            output_path=sparse,
            options=inc_opts
        )
    else:
        maps = pycolmap.incremental_mapping(
            database_path=database,
            image_path=images,
            output_path=sparse
        )
    if not maps:
        raise RuntimeError("No reconstruction produced.")

    model_dir = find_existing_model(sparse) or sparse
    print(f"Using model at: {model_dir}")
    recon = pycolmap.Reconstruction(model_dir)
    export_gt(recon, out_file)


# ---------- entry ----------
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run COLMAP via pycolmap and export GT data.")
    parser.add_argument("--img_dir", type=str, required=True,
                        help="Path to project root (contains images/) OR the images/ folder itself")
    parser.add_argument("--K_txt", type=str, default=None,
                        help="Path to GT intrinsics file (K as 3x3 or fx fy cx cy). If set, intrinsics are fixed.")
    parser.add_argument("--force", action="store_true",
                        help="Force rerun (ignore existing models and DB).")
    args = parser.parse_args()
    main(args)

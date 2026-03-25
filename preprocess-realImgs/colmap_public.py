#!/usr/bin/env python3
# colmap_extract_gt_to_h5.py
# Parse COLMAP text model and export an HDF5 bundle with:
#   names (V,), K (3x3), R_cw (V,3,3), t_cw (V,3), points3D (N,3)
# Matching the layout seen in castle-P19_processed.h5

import argparse
from pathlib import Path
import os
import numpy as np
import pandas as pd
import h5py

# --------------------------
# Parsing utilities (from your original script)
# --------------------------
def parse_cameras_txt(path: Path):
    cameras = {}
    with open(path, "r") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            cam_id = int(parts[0])
            model = parts[1]
            width = int(parts[2]); height = int(parts[3])
            params = list(map(float, parts[4:]))

            fx = fy = cx = cy = None
            if model in ("SIMPLE_PINHOLE", "SIMPLE_RADIAL", "RADIAL", "SIMPLE_RADIAL_FISHEYE"):
                f_ = params[0]
                fx = fy = f_
                cx = params[1]; cy = params[2]
            elif model in ("PINHOLE", "OPENCV", "OPENCV_FISHEYE", "FULL_OPENCV",
                           "FOV", "THIN_PRISM_FISHEYE", "PERSPECTIVE"):
                fx, fy, cx, cy = params[:4]
            else:
                if len(params) >= 4:
                    fx, fy, cx, cy = params[:4]
                elif len(params) >= 3:
                    f_, cx, cy = params[:3]
                    fx = fy = f_
                else:
                    raise ValueError(f"Unsupported camera model/params: {model}, {params}")

            K = np.array([[fx, 0, cx],
                          [0, fy, cy],
                          [0,  0,  1]], dtype=float)
            cameras[cam_id] = dict(model=model, width=width, height=height, params=params,
                                   fx=fx, fy=fy, cx=cx, cy=cy, K=K)
    return cameras

def qvec2rotmat(qvec):
    w, x, y, z = qvec
    R = np.array([
        [1 - 2*y*y - 2*z*z, 2*x*y - 2*z*w,       2*x*z + 2*y*w],
        [2*x*y + 2*z*w,     1 - 2*x*x - 2*z*z,   2*y*z - 2*x*w],
        [2*x*z - 2*y*w,     2*y*z + 2*x*w,       1 - 2*x*x - 2*y*y]
    ], dtype=float)
    return R

def parse_images_txt(path: Path):
    images = {}
    observations = {}
    with open(path, "r") as f:
        lines = [ln.rstrip("\n") for ln in f]

    i = 0
    while i < len(lines):
        line = lines[i].strip()
        if not line or line.startswith("#"):
            i += 1
            continue

        hdr = line.split()
        if len(hdr) < 10:
            i += 1
            continue

        image_id = int(hdr[0])
        qw, qx, qy, qz = map(float, hdr[1:5])
        tx, ty, tz = map(float, hdr[5:8])
        cam_id = int(hdr[8])
        name = " ".join(hdr[9:])

        R = qvec2rotmat([qw, qx, qy, qz])  # world -> camera
        t = np.array([tx, ty, tz], dtype=float)  # world -> camera

        images[image_id] = dict(
            qvec=np.array([qw, qx, qy, qz], dtype=float),
            t=t, R=R, camera_id=cam_id, name=name
        )

        i += 1
        if i < len(lines):
            pts_line = lines[i].strip()
            if pts_line and not pts_line.startswith("#"):
                vals = pts_line.split()
                arr = np.array(list(map(float, vals)), dtype=float)
                if arr.size % 3 != 0:
                    arr = arr[: (arr.size // 3) * 3]
                if arr.size:
                    observations[image_id] = arr.reshape(-1, 3)
        i += 1

    return images, observations

def parse_points3D_txt(path: Path):
    points3D = {}
    with open(path, "r") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            pid = int(parts[0])
            X, Y, Z = map(float, parts[1:4])
            R_, G_, B_ = map(float, parts[4:7])
            err = float(parts[7])
            track_raw = list(map(int, parts[8:]))
            track = list(zip(track_raw[0::2], track_raw[1::2]))
            points3D[pid] = dict(
                XYZ=np.array([X, Y, Z], dtype=float),
                rgb=np.array([R_, G_, B_], dtype=int),
                error=err,
                track=track
            )
    return points3D

# --------------------------
# Helpers to match your H5
# --------------------------
def numeric_key(s: str):
    """Sort like your ref script: prefer numeric basenames if possible."""
    base = os.path.splitext(os.path.basename(s))[0]
    try:
        return (0, int(base))
    except ValueError:
        return (1, base)

def read_K_txt(path: str):
    with open(path, "r") as f:
        vals = [float(x) for x in f.read().replace(",", " ").split()]
    if len(vals) == 9:
        return np.array(vals, dtype=float).reshape(3, 3)
    elif len(vals) >= 4:
        fx, fy, cx, cy = vals[:4]
        return np.array([[fx, 0, cx], [0, fy, cy], [0, 0, 1]], float)
    raise ValueError(f"Unrecognized K format in {path}")

# --------------------------
# Main
# --------------------------
def main():
    ap = argparse.ArgumentParser(
        description="Extract COLMAP text model to HDF5 with datasets: names, K, R_cw, t_cw, points3D."
    )
    ap.add_argument("--model_dir", required=True,
                    help="Directory containing cameras.txt, images.txt, points3D.txt")
    ap.add_argument("--out_path", required=True,
                    help="Output HDF5 path, e.g., bundle.h5")
    ap.add_argument("--min_views", type=int, default=4,
                    help="Keep 3D points seen in at least this many images (default: 4)")
    ap.add_argument("--K_txt", default=None,
                    help="Optional K override (3x3 or 'fx fy cx cy')")
    args = ap.parse_args()

    model_dir = Path(args.model_dir)
    cam_file = model_dir / "cameras.txt"
    img_file = model_dir / "images.txt"
    pts_file = model_dir / "points3D.txt"
    for p in (cam_file, img_file, pts_file):
        if not p.exists():
            raise FileNotFoundError(f"Missing required file: {p}")

    # Parse COLMAP text
    cameras = parse_cameras_txt(cam_file)
    images, _ = parse_images_txt(img_file)
    points3D = parse_points3D_txt(pts_file)

    # Order views by name using the same rule as your reference (numeric basename if possible)
    # Build name->image map and check uniqueness
    name_to_img = {}
    for img_id, im in images.items():
        nm = im["name"]
        if nm in name_to_img:
            raise ValueError(f"Duplicate image name detected: {nm}")
        name_to_img[nm] = im

    names = sorted(name_to_img.keys(), key=numeric_key)
    V = len(names)

    # Choose intrinsics K
    if args.K_txt:
        K = read_K_txt(args.K_txt)
        print(f"Using intrinsics from {args.K_txt}")
    else:
        # Use the K from the camera of the first view
        first_cam_id = name_to_img[names[0]]["camera_id"]
        K = np.asarray(cameras[first_cam_id]["K"], dtype=float)
        print("Using first view’s K as shared intrinsics.")

    # Build R_cw and t_cw (world->camera) in the requested order
    R_cw = np.stack([np.asarray(name_to_img[n]["R"], float) for n in names], axis=0)
    t_cw = np.stack([np.asarray(name_to_img[n]["t"], float).reshape(3) for n in names], axis=0)

    # Filter and pack 3D points as (N,3) XYZ only
    XYZ_list = []
    for pid, p in points3D.items():
        if len(p["track"]) >= args.min_views:
            XYZ_list.append(p["XYZ"])
    if len(XYZ_list):
        points_array = np.vstack(XYZ_list).astype(float)
    else:
        points_array = np.empty((0, 3), dtype=float)

    # HDF5 string dtype for names
    str_dt = h5py.string_dtype(encoding="utf-8")

    # Write H5
    out_path = Path(args.out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(out_path, "w") as f:
        f.create_dataset("names", data=np.array(names, dtype=str_dt))
        f.create_dataset("K", data=K)
        f.create_dataset("R_cw", data=R_cw, compression="gzip")
        f.create_dataset("t_cw", data=t_cw, compression="gzip")
        f.create_dataset("points3D", data=points_array, compression="gzip")

    # Summary
    print("=== Summary (H5) ===")
    print(f"Views (V) : {V}")
    print(f"K shape   : {K.shape}")
    print(f"R_cw      : {R_cw.shape}")
    print(f"t_cw      : {t_cw.shape}")
    print(f"points3D  : {points_array.shape}")
    print(f"Saved H5  : {out_path}")

if __name__ == "__main__":
    main()

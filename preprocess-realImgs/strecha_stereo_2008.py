#!/usr/bin/env python3
"""
strecha_extract_gt_to_h5.py

Extract ground-truth intrinsics/extrinsics and 3D points from Strecha MVS datasets
and save an HDF5 with datasets identical to the reference bundle:
  - names    : (V,) UTF-8 strings (image basenames, e.g. rdimage.000.ppm)
  - K        : (3,3) shared intrinsics (default: first view’s K)
  - R_cw     : (V,3,3) world->camera rotations
  - t_cw     : (V,3) world->camera translations
  - points3D : (N,3) aggregated XYZ (intersection by default, or union if --union)

Projection convention in Strecha files:
    x ~ K [ R^T | -R^T t ] X
so we use:
    R_cw = R^T
    t_cw = -R^T t
"""

import argparse
from pathlib import Path
import re
from typing import Dict
import numpy as np
import h5py


# --------------------------------------------------------
# Parsing utilities
# --------------------------------------------------------
def parse_camera_file(path: Path) -> dict:
    """Parse a single .camera file."""
    with open(path, "r") as f:
        lines = [l.strip() for l in f if l.strip()]

    if len(lines) < 8:
        raise ValueError(f"Unexpected .camera format in {path}")

    def row(i: int):
        return [float(x) for x in lines[i].split()]

    K = np.array([row(0), row(1), row(2)], dtype=float)
    k = np.array(row(3), dtype=float)
    R = np.array([row(4), row(5), row(6)], dtype=float)
    t = np.array(row(7), dtype=float)
    wh = tuple(int(float(x)) for x in row(8)) if len(lines) > 8 else None

    R_cw = R.T
    t_cw = -R.T @ t

    return {
        "K": K, "k_radial": k,
        "R_file": R, "t_file": t,
        "R_cw": R_cw, "t_cw": t_cw,
        "size_wh": wh
    }


def parse_3dpoints_file(path: Path) -> np.ndarray:
    """Parse a .3Dpoints file."""
    with open(path, "r") as f:
        toks = f.read().split()
    dims = int(float(toks[0]))
    if dims != 3:
        raise ValueError(f"Expected 3 dims in {path}, got {dims}")
    n = int(float(toks[1]))
    data = list(map(float, toks[2:]))
    if len(data) != n * dims:
        raise ValueError(f"Expected {n*dims} floats, got {len(data)}")
    return np.array(data, dtype=float).reshape(n, dims)


def _match_counts(p: np.ndarray, q: np.ndarray, eps: float) -> np.ndarray:
    diffs = np.abs(q - p)
    return np.all(diffs <= eps, axis=1)


def find_common_points(points_by_view: Dict[str, np.ndarray], eps: float = 1e-6) -> np.ndarray:
    """Intersection of points across all views (approx. equality)."""
    if not points_by_view:
        return np.empty((0, 3))
    items = sorted(points_by_view.items(), key=lambda kv: kv[1].shape[0])
    _, base = items[0]
    others = [pts for _, pts in items[1:]]
    out = []
    for p in base:
        if all(_match_counts(p, q, eps).any() for q in others):
            out.append(p)
    return np.vstack(out) if out else np.empty((0, 3))


def union_points(points_by_view: Dict[str, np.ndarray], eps: float = 1e-6) -> np.ndarray:
    """Union of points across views (deduped on a grid of size eps)."""
    if not points_by_view:
        return np.empty((0, 3))
    all_pts = np.vstack(list(points_by_view.values()))
    if eps <= 0:
        uniq, idx = np.unique(all_pts, axis=0, return_index=True)
        return uniq[np.argsort(idx)]
    grid = np.round(all_pts / eps).astype(np.int64)
    keys = [tuple(r) for r in grid]
    first_idx, keep = {}, []
    for i, k in enumerate(keys):
        if k not in first_idx:
            first_idx[k] = i
            keep.append(i)
    keep = np.array(sorted(keep), dtype=int)
    return all_pts[keep]


def read_K_txt(path: Path) -> np.ndarray:
    """Read K from text: either 9 numbers (3x3) or 'fx fy cx cy'."""
    with open(path, "r") as f:
        vals = [float(x) for x in f.read().replace(",", " ").split()]
    if len(vals) == 9:
        return np.array(vals, dtype=float).reshape(3, 3)
    if len(vals) >= 4:
        fx, fy, cx, cy = vals[:4]
        return np.array([[fx, 0, cx], [0, fy, cy], [0, 0, 1]], float)
    raise ValueError(f"Unrecognised K format in {path}")


def numeric_key(s: str):
    """Sort filenames like rdimage.000.ppm in numeric order."""
    match = re.search(r"(\d+)", s)
    return int(match.group(1)) if match else s


# --------------------------------------------------------
# Main
# --------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(
        description="Extract Strecha MVS dataset to HDF5 (names, K, R_cw, t_cw, points3D)."
    )
    ap.add_argument("--root", type=Path, required=True,
                    help="Directory with <image>.camera and <image>.3Dpoints files")
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--intersection", action="store_true", help="Use intersection of points (default).")
    mode.add_argument("--union", action="store_true", help="Use union of points (deduped).")
    ap.add_argument("--eps", type=float, default=1e-6, help="Matching tolerance (default: 1e-6)")
    ap.add_argument("--out_h5", type=Path, required=True, help="Output HDF5 path (e.g., bundle.h5)")
    ap.add_argument("--K_txt", type=Path, default=None, help="Optional K override (3x3 or 'fx fy cx cy')")
    args = ap.parse_args()

    # --------------------------------------------------------
    # Discover all image basenames automatically
    # --------------------------------------------------------
    camera_files = sorted(args.root.glob("*.camera"))
    if not camera_files:
        raise FileNotFoundError(f"No .camera files found in {args.root}")

    # e.g. rdimage.000.ppm.camera -> rdimage.000.ppm
    image_names = [p.name.replace(".camera", "") for p in camera_files]
    image_names.sort(key=numeric_key)

    print(f"Discovered {len(image_names)} views:")
    for nm in image_names:
        print(f"  - {nm}")

    # --------------------------------------------------------
    # Parse per-view data
    # --------------------------------------------------------
    Ks, Rcws, Tcws, points_by_view = {}, {}, {}, {}
    for name in image_names:
        cam = parse_camera_file(args.root / f"{name}.camera")
        Ks[name] = cam["K"]
        Rcws[name] = cam["R_cw"]
        Tcws[name] = cam["t_cw"]
        pts_path = args.root / f"{name}.3Dpoints"
        if not pts_path.exists():
            print(f"⚠️  Missing {pts_path}, skipping point cloud.")
            continue
        points_by_view[name] = parse_3dpoints_file(pts_path)

    # --------------------------------------------------------
    # Aggregate 3D points
    # --------------------------------------------------------
    if args.union:
        P_all = union_points(points_by_view, eps=args.eps)
        mode_str = "UNION"
    else:
        P_all = find_common_points(points_by_view, eps=args.eps)
        mode_str = "INTERSECTION"

    # --------------------------------------------------------
    # Select shared K
    # --------------------------------------------------------
    if args.K_txt:
        K_shared = read_K_txt(args.K_txt)
        print(f"Using intrinsics from {args.K_txt}")
    else:
        K_shared = np.asarray(Ks[image_names[0]], dtype=float)
        print("Using first view’s K as shared intrinsics.")

    # --------------------------------------------------------
    # Stack extrinsics
    # --------------------------------------------------------
    R_cw = np.stack([np.asarray(Rcws[n], float) for n in image_names], axis=0)
    t_cw = np.stack([np.asarray(Tcws[n], float).reshape(3) for n in image_names], axis=0)

    # --------------------------------------------------------
    # Write HDF5
    # --------------------------------------------------------
    str_dt = h5py.string_dtype(encoding="utf-8")
    args.out_h5.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(args.out_h5, "w") as f:
        f.create_dataset("names", data=np.array(image_names, dtype=str_dt))
        f.create_dataset("K", data=K_shared)
        f.create_dataset("R_cw", data=R_cw, compression="gzip")
        f.create_dataset("t_cw", data=t_cw, compression="gzip")
        f.create_dataset("points3D", data=P_all.astype(float), compression="gzip")

    # --------------------------------------------------------
    # Summary
    # --------------------------------------------------------
    print("\n=== Summary (H5) ===")
    print(f"Views      : {len(image_names)}")
    print(f"K shape    : {K_shared.shape}")
    print(f"R_cw shape : {R_cw.shape}")
    print(f"t_cw shape : {t_cw.shape}")
    print(f"points3D   : {P_all.shape} ({mode_str})")
    print(f"Saved H5   : {args.out_h5}")


if __name__ == "__main__":
    main()

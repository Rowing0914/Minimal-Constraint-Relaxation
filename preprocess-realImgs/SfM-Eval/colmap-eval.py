#!/usr/bin/env python3
import argparse
import os
import numpy as np

# reprojection error is optional
try:
    import pycolmap
    HAVE_PYCOLMAP = True
except ImportError:
    HAVE_PYCOLMAP = False


def read_K_from_txt(spec: str):
    """spec: path to file, or literal like '[fx, fy, cx, cy]'"""
    if os.path.isfile(spec):
        with open(spec, "r") as f:
            txt = f.read()
    else:
        txt = spec

    txt = txt.strip().replace(",", " ").replace("[", " ").replace("]", " ")
    vals = [float(x) for x in txt.split() if x]

    if len(vals) == 9:
        K = np.array(vals).reshape(3, 3)
        fx, fy, cx, cy = K[0, 0], K[1, 1], K[0, 2], K[1, 2]
    elif len(vals) >= 4:
        fx, fy, cx, cy = vals[0], vals[1], vals[2], vals[3]
    else:
        raise ValueError("Bad K format")
    return fx, fy, cx, cy


def read_K_est_from_metrics(path: str):
    fx = fy = cx = cy = None
    with open(path, "r") as f:
        for line in f:
            L = line.strip()
            if L.startswith("fx"): fx = float(L.split("=")[1])
            if L.startswith("fy"): fy = float(L.split("=")[1])
            if L.startswith("cx"): cx = float(L.split("=")[1])
            if L.startswith("cy"): cy = float(L.split("=")[1])
    if None in (fx, fy, cx, cy):
        raise RuntimeError("Could not parse fx/fy/cx/cy")
    return fx, fy, cx, cy


def delta_fg_uv(fx, fy, cx, cy, fgt, ggt, ugt, vgt):
    dfg = 0.5 * ((abs(fx - fgt) / max(1e-12, fgt)) +
                 (abs(fy - ggt) / max(1e-12, ggt)))
    duv = 0.5 * ((abs(cx - ugt) / max(1e-12, ugt)) +
                 (abs(cy - vgt) / max(1e-12, vgt)))
    return dfg, duv


def compute_reproj_error(sparse_dir: str, img_dir: str):
    recon = pycolmap.Reconstruction(sparse_dir)
    cams = recon.cameras
    images = recon.images
    points3D = recon.points3D

    residuals = []
    for img_id, img in images.items():
        cam = cams[img.camera_id]
        K = cam.calibration_matrix()

        T = img.cam_from_world() if callable(img.cam_from_world) else img.cam_from_world
        R = T.rotation.matrix()
        t = T.translation.reshape(3, 1)

        for p2D in img.points2D:
            pid = getattr(p2D, "point3D_id", getattr(p2D, "point3d_id", -1))
            if pid is None or pid == -1 or pid not in points3D:
                continue

            P3D = points3D[pid].xyz.reshape(3, 1)
            Xc = R @ P3D + t
            if Xc[2, 0] <= 0:
                continue
            x_proj = K @ (Xc / Xc[2, 0])
            dx = x_proj[0, 0] - p2D.xy[0]
            dy = x_proj[1, 0] - p2D.xy[1]
            residuals.append(np.sqrt(dx*dx + dy*dy))

    if not residuals:
        return float("nan")
    return float(np.mean(residuals))


def parse_args():
    ap = argparse.ArgumentParser(description="Evaluate COLMAP intrinsics vs GT")
    ap.add_argument("--metrics", required=True, help="Path to colmap_metrics.txt")
    ap.add_argument("--gt_K", required=True, help="GT K: file or literal")
    ap.add_argument("--sparse", default=None, help="Sparse model dir")
    ap.add_argument("--img_dir", default=None, help="Image dir")
    return ap.parse_args()


def main():
    args = parse_args()

    fx_e, fy_e, cx_e, cy_e = read_K_est_from_metrics(args.metrics)
    fx_g, fy_g, cx_g, cy_g = read_K_from_txt(args.gt_K)

    dfg, duv = delta_fg_uv(fx_e, fy_e, cx_e, cy_e, fx_g, fy_g, cx_g, cy_g)

    reproj = float("nan")
    if args.sparse and HAVE_PYCOLMAP:
        reproj = compute_reproj_error(args.sparse, args.img_dir or "")

    # ---- Write CSV next to metrics ----
    metrics_dir = os.path.dirname(os.path.abspath(args.metrics))
    metrics_base = os.path.basename(args.metrics)
    out_path = os.path.join(metrics_dir, "colmap_errors.csv")

    header_needed = not os.path.exists(out_path)
    with open(out_path, "a") as f:
        if header_needed:
            f.write("metrics_file,fx_est,fy_est,cx_est,cy_est,"
                    "fx_gt,fy_gt,cx_gt,cy_gt,dfg,duv,reproj\n")
        f.write(f"{metrics_base},{fx_e:.6f},{fy_e:.6f},{cx_e:.6f},{cy_e:.6f},"
                f"{fx_g:.6f},{fy_g:.6f},{cx_g:.6f},{cy_g:.6f},"
                f"{dfg:.6e},{duv:.6e},{reproj:.6e}\n")

    print(f"[CSV] Wrote: {out_path}")


if __name__ == "__main__":
    main()

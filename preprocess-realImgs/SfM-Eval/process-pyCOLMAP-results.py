#!/usr/bin/env python3
# convert_colmap_npz_to_h5.py
import argparse, os
import numpy as np
import h5py

def read_K_txt(path: str):
    with open(path, "r") as f:
        vals = [float(x) for x in f.read().replace(",", " ").split()]
    if len(vals) == 9:
        return np.array(vals, dtype=float).reshape(3, 3)
    elif len(vals) >= 4:
        fx, fy, cx, cy = vals[:4]
        return np.array([[fx, 0, cx], [0, fy, cy], [0, 0, 1]], float)
    raise ValueError(f"Unrecognized K format in {path}")

def numeric_key(s: str):
    base = os.path.splitext(os.path.basename(s))[0]
    try:
        return (0, int(base))
    except ValueError:
        return (1, s)

def main():
    ap = argparse.ArgumentParser(description="Repack COLMAP GT .npz -> .h5 (Julia-friendly)")
    ap.add_argument("--gt_path", required=True)
    ap.add_argument("--out_path", required=True)  # e.g. bundle.h5
    ap.add_argument("--K_txt", default=None, help="Optional K (3x3 or 'fx fy cx cy')")
    args = ap.parse_args()

    data = np.load(args.gt_path, allow_pickle=True)
    pts3D = np.asarray(data["points3D"], dtype=float)
    Ks = data["Ks"].item()
    Rs = data["Rs_cw"].item()
    ts = data["ts_cw"].item()

    names = sorted(Ks.keys(), key=numeric_key)
    V = len(names)

    if args.K_txt:
        K = read_K_txt(args.K_txt)
        print("Using intrinsics from", args.K_txt)
    else:
        K = np.asarray(Ks[names[0]], dtype=float)
        print("Using first view’s K as shared intrinsics.")

    R_cw = np.stack([np.asarray(Rs[n], float) for n in names], axis=0)  # (V,3,3)
    t_cw = np.stack([np.asarray(ts[n], float).reshape(3) for n in names], axis=0)  # (V,3)

    # HDF5: store UTF-8 strings safely
    str_dt = h5py.string_dtype(encoding="utf-8")

    with h5py.File(args.out_path, "w") as f:
        f.create_dataset("names", data=np.array(names, dtype=str_dt))
        f.create_dataset("K", data=K)
        f.create_dataset("R_cw", data=R_cw, compression="gzip")
        f.create_dataset("t_cw", data=t_cw, compression="gzip")
        f.create_dataset("points3D", data=pts3D, compression="gzip")

    print(f"✅ Wrote {args.out_path} with datasets: names, K, R_cw, t_cw, points3D")

if __name__ == "__main__":
    main()

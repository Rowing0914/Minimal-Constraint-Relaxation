#!/usr/bin/env python3
"""
Parse .camera files and extract R, t (and friends).

Assumed layout per file (order matters):
1) 3x3 intrinsics K
2) 3 distortion numbers (optional; ignored if missing)
3) 3x3 rotation R (world -> camera)
4) 3 translation numbers t (world -> camera)
5) 2 image size numbers (w, h) (optional)

The parser is permissive: it strips brackets/commas and reads floats in order.
"""

from __future__ import annotations
import re
from pathlib import Path
from typing import Dict, Optional, Tuple, List
import numpy as np

FLOAT_RE = re.compile(r"[-+]?(?:\d*\.\d+|\d+)(?:[eE][-+]?\d+)?")

def _extract_floats(text: str) -> List[float]:
    """Return all floats found in text (commas/brackets are ignored)."""
    return [float(x) for x in FLOAT_RE.findall(text)]

def _take(vals: List[float], n: int) -> np.ndarray:
    """Pop first n values as a numpy array."""
    if len(vals) < n:
        raise ValueError(f"Expected {n} more values, but only {len(vals)} remain.")
    out = np.array(vals[:n], dtype=float)
    del vals[:n]
    return out

def parse_camera_file(path: Path, expect_distortion: bool = True) -> Dict[str, np.ndarray]:
    """
    Parse a single .camera file.

    Parameters
    ----------
    path : Path
        Path to the .camera file.
    expect_distortion : bool
        If True, attempt to read 3 distortion values after K (ignored if absent).

    Returns
    -------
    dict with:
      - 'K'      : (3,3)
      - 'R_cw'   : (3,3) world -> camera
      - 't_cw'   : (3,)  world -> camera
      - 'C'      : (3,)  camera centre in world coords (-R^T t)
      - 'T_cw'   : (4,4) [R|t]
      - 'T_wc'   : (4,4) [R^T | C]
      - 'size'   : (2,)  optional (w,h) if present
    """
    text = path.read_text(encoding="utf-8", errors="ignore")
    vals = _extract_floats(text)

    # K (3x3)
    K = _take(vals, 9).reshape(3, 3)

    # Optional distortion (3 numbers). If fewer than 3 remain, skip.
    if expect_distortion and len(vals) >= 3:
        # Peek to decide: some files may omit distortion but continue with clear R (9 numbers).
        # Heuristic: if remaining count fits exactly 9 (R) + 3 (t) [+ 2 (size)], then skip distortion.
        rem = len(vals)
        fits_without_dist = (rem == 9 + 3) or (rem == 9 + 3 + 2) or (rem > 9 + 3 + 2)
        # If there are MANY remaining numbers, allow reading distortion.
        if not fits_without_dist:
            _ = _take(vals, 3)  # ignored

    # R (3x3)
    R_cw = _take(vals, 9).reshape(3, 3)

    # t (3,)
    t_cw = _take(vals, 3)

    # Optional image size (w, h)
    size = None
    if len(vals) >= 2:
        size = _take(vals, 2)

    # Derived quantities
    R_wc = R_cw.T
    C = -R_wc @ t_cw  # camera centre in world coords

    T_cw = np.eye(4)
    T_cw[:3, :3] = R_cw
    T_cw[:3, 3] = t_cw

    T_wc = np.eye(4)
    T_wc[:3, :3] = R_wc
    T_wc[:3, 3] = C

    out = {
        "K": K,
        "R_cw": R_cw,
        "t_cw": t_cw,
        "C": C,
        "T_cw": T_cw,
        "T_wc": T_wc,
    }
    if size is not None:
        out["size"] = size
    return out

def load_cameras(root: Path, pattern: str = "*.camera") -> Dict[str, Dict[str, np.ndarray]]:
    """
    Load all .camera files under `root` matching `pattern`.

    Returns dict keyed by stem (e.g., '0000.jpg.camera' -> '0000.jpg').
    """
    results: Dict[str, Dict[str, np.ndarray]] = {}
    files = sorted(root.rglob(pattern))
    if not files:
        raise FileNotFoundError(f"No files matching {pattern} under {root}")
    for f in files:
        try:
            info = parse_camera_file(f)
            key = f.stem  # e.g. '0000.jpg' for '0000.jpg.camera'
            results[key] = info
        except Exception as e:
            raise RuntimeError(f"Failed to parse {f}: {e}") from e
    return results

def main():
    import argparse
    np.set_printoptions(suppress=True, linewidth=120)
    parser = argparse.ArgumentParser(description="Extract Rs and ts from .camera files.")
    parser.add_argument("path", type=str, help="Path to a .camera file or a directory containing them.")
    parser.add_argument("--pattern", type=str, default="*.camera", help="Glob pattern if path is a directory.")
    args = parser.parse_args()

    p = Path(args.path)
    cams = load_cameras(p, args.pattern)
    print(f"Loaded {len(cams)} camera(s) from {p}")
    for key, cam in cams.items():
        print(f"\n# {key}")
        print(cam)

if __name__ == "__main__":
    main()

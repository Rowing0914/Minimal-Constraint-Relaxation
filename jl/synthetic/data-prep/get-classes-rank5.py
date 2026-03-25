#!/usr/bin/env python3
import argparse
import ast
import os
from typing import List, Tuple, Optional
import pandas as pd

Trip = Tuple[List[int], List[int], List[int]]

# ---------- utils ----------
def extract_combs(df: pd.DataFrame) -> List[Trip]:
    combs: List[Trip] = []
    for eq in df.get("eqs", []):
        try:
            a, b, c = ast.literal_eval(eq)
            combs.append((list(a), list(b), list(c)))
        except Exception:
            pass
    return combs

def len_pattern(trip: Trip):
    a, b, c = trip
    return (len(a), len(b), len(c))

def is_122(trip: Trip) -> bool:
    return len_pattern(trip) == (1, 2, 2)

def permute_122(trip: Trip) -> Tuple[Trip, Trip]:
    # 122 -> 212, 221
    a, b, c = trip
    return (b, a, c), (b, c, a)

def swap_2nd_3rd(trip: Trip) -> Optional[Trip]:
    """Swap b and c ONLY if they differ; otherwise return None to skip redundant swaps."""
    a, b, c = trip
    if b == c:
        return None
    return (a, c, b)

def dedup(triples: List[Trip]) -> List[Trip]:
    seen = set()
    out: List[Trip] = []
    for a, b, c in triples:
        key = (tuple(a), tuple(b), tuple(c))
        if key not in seen:
            seen.add(key)
            out.append((a, b, c))
    return out

def write_julia_triples(triples: List[Trip], path: str) -> None:
    triples = dedup(triples)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write("combs = [\n")
        for i, (a, b, c) in enumerate(triples):
            a_str = ",".join(map(str, a))
            b_str = ",".join(map(str, b))
            c_str = ",".join(map(str, c))
            comma = "," if i < len(triples) - 1 else ""
            f.write(f"([{a_str}], [{b_str}], [{c_str}]){comma}\n")
        f.write("]")
    print(f"Wrote {len(triples)} triples → {path}")

def build_sets_122(df: pd.DataFrame):
    base_122, perm_212, perm_221 = [], [], []
    for trip in extract_combs(df):
        if not is_122(trip):
            continue
        base_122.append(trip)
        p212, p221 = permute_122(trip)
        perm_212.append(p212); perm_221.append(p221)
    return base_122, perm_212, perm_221

def df_filter_122(df: pd.DataFrame) -> pd.DataFrame:
    """Keep only rows whose eqs parse to a 1-2-2 pattern."""
    keep = []
    for s in df["eqs"].astype(str).tolist():
        ok = False
        try:
            a, b, c = ast.literal_eval(s)
            ok = (len(list(a)) == 1 and len(list(b)) == 2 and len(list(c)) == 2)
        except Exception:
            ok = False
        keep.append(ok)
    out = df[pd.Series(keep, index=df.index)]
    return out

# ---------- buckets ----------
def pick_top_middle_worst(df_eq5: pd.DataFrame, k: int) -> dict:
    df = df_eq5.copy()
    df = df.sort_values("sum_mpe").reset_index(drop=True)

    k = min(k, len(df))
    top = df.head(k)
    worst = df.tail(k)

    mid_start = max(0, (len(df) // 2) - (k // 2))
    middle = df.iloc[mid_start: mid_start + k]

    return {"top": top, "middle": middle, "worst": worst}

# ---------- CSV to match aggregator layout ----------
def save_bucket_csv_like_aggregator(subdf: pd.DataFrame, csv_out_root: str, std_tag: str, bucket: str, k: int) -> None:
    """
    Write: <csv_out_root>/out/122-<bucket><k>/<std_tag>.csv
    Columns: eqs, sum_mpe
    Only 122-pattern rows, sorted by sum_mpe.
    """
    df122 = df_filter_122(subdf)
    if df122.empty:
        print(f"[warn] No 122 rows for bucket={bucket}; skipping CSV.")
        return

    df122 = df122.sort_values("sum_mpe")
    out_dir = os.path.join(csv_out_root, f"122-{bucket}{k}")
    os.makedirs(out_dir, exist_ok=True)
    out_csv = os.path.join(out_dir, f"{std_tag}.csv")

    df122[["eqs", "sum_mpe"]].to_csv(out_csv, index=False)
    print(f"wrote: {out_csv} (rows={len(df122)})")

# ---------- main ----------
def main():
    ap = argparse.ArgumentParser(description="Select rank-5 systems, bucket by sum_mpe, emit Julia triples and CSVs (separate roots).")
    ap.add_argument("--csv", required=True, help="Input CSV with jac_rank, eqs, sum_mpe columns.")
    ap.add_argument("--out-dir", required=True, help="Output root for Julia files (e.g., synthetic/results/rank-eq5).")
    ap.add_argument("--csv-out-dir", required=True, help="Output root for CSVs (e.g., synthetic/results/rank-eq5).")
    ap.add_argument("--k", type=int, default=10, help="Per-bucket size; also used in directory suffix (e.g., top10).")
    ap.add_argument("--std-tag", required=True, help="std tag for file naming (e.g., std00, std02).")
    args = ap.parse_args()

    df = pd.read_csv(args.csv)
    df_eq5 = df[df["jac_rank"] == 5].copy()
    if "sum_mpe" not in df_eq5.columns:
        raise ValueError("Input CSV must contain 'sum_mpe'.")

    buckets = pick_top_middle_worst(df_eq5, args.k)

    # combine top / middle / worst into single CSVs and save it
    out_path = os.path.join(args.out_dir, f"combined_{args.std_tag}.csv")
    os.makedirs(args.out_dir, exist_ok=True)

    combined = []
    for name, df_part in buckets.items():
        df_labeled = df_part[["eqs", "sum_mpe"]].copy()
        df_labeled["bucket"] = name
        combined.append(df_labeled)

    pd.concat(combined, ignore_index=True).to_csv(out_path, index=False)
    print(f"Saved combined CSV → {out_path}")

    for bucket_name, subdf in buckets.items():
        # ---- CSV (goes under csv_out_dir)
        save_bucket_csv_like_aggregator(subdf, args.csv_out_dir, args.std_tag, bucket_name, args.k)

        # ---- Julia files (go under out-dir)
        b122, b212, b221 = build_sets_122(subdf)

        os.makedirs(args.out_dir, exist_ok=True)
        suffix = f"{bucket_name}{len(subdf)}.jl"
        write_julia_triples(b122, os.path.join(args.out_dir, f"122-{suffix}"))
        write_julia_triples(b212, os.path.join(args.out_dir, f"212-{suffix}"))
        write_julia_triples(b221, os.path.join(args.out_dir, f"221-{suffix}"))

        swapped_122 = [t for t in (swap_2nd_3rd(x) for x in b122) if t is not None]
        jl_name = f"122swap-{bucket_name}{len(subdf)}.jl"
        write_julia_triples(swapped_122, os.path.join(args.out_dir, jl_name))

if __name__ == "__main__":
    main()

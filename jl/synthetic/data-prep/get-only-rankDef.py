#!/usr/bin/env python3
import argparse
import ast
import os
import random
from typing import List, Tuple
import pandas as pd

Trip = Tuple[List[int], List[int], List[int]]

# ---------- utils ----------
def extract_combs(df: pd.DataFrame) -> List[Trip]:
    combs: List[Trip] = []
    for eq in df["eqs"]:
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
    a, b, c = trip
    return (b, a, c), (b, c, a)  # 212, 221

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
    print(f"Wrote {len(triples)} triples -> {path}")

def sample_preserve_order(items: List[Trip], frac: float, seed: int) -> List[Trip]:
    n = len(items)
    if n == 0 or frac <= 0:
        return []
    k = max(1, int(round(n * frac)))
    rng = random.Random(seed)
    idxs = sorted(rng.sample(range(n), k))
    return [items[i] for i in idxs]

def build_sets(df: pd.DataFrame):
    base_122, perm_212, perm_221 = [], [], []
    for trip in extract_combs(df):
        if not is_122(trip):
            continue
        base_122.append(trip)
        p212, p221 = permute_122(trip)
        perm_212.append(p212); perm_221.append(p221)
    return base_122, perm_212, perm_221

# ---------- main ----------
def main():
    ap = argparse.ArgumentParser(add_help=False)
    ap.add_argument("--csv", required=True)          # e.g., std00.csv
    ap.add_argument("--out-dir", required=True)      # where .jl files go
    ap.add_argument("--sample-frac", type=float, default=0.10)
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    df = pd.read_csv(args.csv)

    # Split by rank condition
    df_lt5 = df[df["jac_rank"] < 5].copy()
    df_eq5 = df[df["jac_rank"] == 5].copy()

    # Build full sets (122 + perms) for each condition
    lt5_122, lt5_212, lt5_221 = build_sets(df_lt5)
    eq5_122, eq5_212, eq5_221 = build_sets(df_eq5)

    # Write full sets
    write_julia_triples(lt5_122, os.path.join(args.out_dir, "jac_rank_def_122.jl"))
    write_julia_triples(lt5_212, os.path.join(args.out_dir, "jac_rank_def_212.jl"))
    write_julia_triples(lt5_221, os.path.join(args.out_dir, "jac_rank_def_221.jl"))

    write_julia_triples(eq5_122, os.path.join(args.out_dir, "jac_rank_eq5_122.jl"))
    write_julia_triples(eq5_212, os.path.join(args.out_dir, "jac_rank_eq5_212.jl"))
    write_julia_triples(eq5_221, os.path.join(args.out_dir, "jac_rank_eq5_221.jl"))

    # 10% samples (from 122 only), with corresponding perms
    lt5_122_sample = sample_preserve_order(lt5_122, args.sample_frac, args.seed)
    eq5_122_sample = sample_preserve_order(eq5_122, args.sample_frac, args.seed)

    lt5_212_sample, lt5_221_sample = [], []
    for trip in lt5_122_sample:
        p212, p221 = permute_122(trip)
        lt5_212_sample.append(p212); lt5_221_sample.append(p221)

    eq5_212_sample, eq5_221_sample = [], []
    for trip in eq5_122_sample:
        p212, p221 = permute_122(trip)
        eq5_212_sample.append(p212); eq5_221_sample.append(p221)

    # Write sampled sets
    write_julia_triples(lt5_122_sample, os.path.join(args.out_dir, "jac_rank_def_122_sample.jl"))
    write_julia_triples(lt5_212_sample, os.path.join(args.out_dir, "jac_rank_def_212_sample.jl"))
    write_julia_triples(lt5_221_sample, os.path.join(args.out_dir, "jac_rank_def_221_sample.jl"))

    write_julia_triples(eq5_122_sample, os.path.join(args.out_dir, "jac_rank_eq5_122_sample.jl"))
    write_julia_triples(eq5_212_sample, os.path.join(args.out_dir, "jac_rank_eq5_212_sample.jl"))
    write_julia_triples(eq5_221_sample, os.path.join(args.out_dir, "jac_rank_eq5_221_sample.jl"))

    print({
        "lt5_122_total": len(lt5_122),
        "lt5_122_sample": len(lt5_122_sample),
        "eq5_122_total": len(eq5_122),
        "eq5_122_sample": len(eq5_122_sample),
    })

if __name__ == "__main__":
    main()

from itertools import combinations, product
import os

indices = range(15)
pairs = list(combinations(indices, 2))
T = {(0,1),(0,2),(1,2),(4,7),(4,9),(7,9),(8,12),(8,14),(12,14)}

base = []
for first in indices:
    for p2, p3 in product(pairs, repeat=2):
        if p2 in T or p3 in T:
            base.append(([first], list(p2), list(p3)))  # (1,2,2)

def write_jl(path, triples):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write("combs = [\n")
        for i, (a, b, c) in enumerate(triples):
            a_str = ",".join(map(str, a))
            b_str = ",".join(map(str, b))
            c_str = ",".join(map(str, c))
            end = "\n" if i == len(triples) - 1 else ",\n"
            f.write(f"([{a_str}], [{b_str}], [{c_str}]){end}")
        f.write("]")

outdir = "data/underconst"
write_jl(f"{outdir}/122.jl", base)                           # (1,2,2)
write_jl(f"{outdir}/212.jl", [(b, a, c) for a, b, c in base])  # (2,1,2)
write_jl(f"{outdir}/221.jl", [(b, c, a) for a, b, c in base])  # (2,2,1)

print(f"Saved 27135 combinations each to {outdir}/122.jl, 212.jl, and 221.jl")

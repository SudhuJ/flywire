from itertools import combinations
from pathlib import Path

import pandas as pd

FILES = {
    "banc": "../data/banc_626_edge_list.csv",
    "manc": "../data/manc_1.2.1_edge_list.csv",
    "maol": "../data/maol_1.1_edge_list.csv",
    "mcns": "../data/mcns_0.9_edge_list.csv",
    "fafb": "../data/fafb_783_edge_list.csv",
}

graphs = {}
nodes = {}

for name, fn in FILES.items():
    print(f"Loading {name}")

    df = pd.read_csv(fn)

    src = df.iloc[:, 0].astype("int64")
    dst = df.iloc[:, 1].astype("int64")

    edges = set(zip(src, dst))

    verts = set(src)
    verts.update(dst)

    graphs[name] = edges
    nodes[name] = verts

    print(f"  nodes={len(verts):,} edges={len(edges):,}")

print("\nPAIRWISE NODE INTERSECTIONS")
for a, b in combinations(FILES, 2):
    inter = nodes[a] & nodes[b]
    print(f"{a:5s} {b:5s}: {len(inter):,}")

print("\nTRIPLE NODE INTERSECTIONS")

for a, b, c in combinations(FILES, 3):
    inter = nodes[a] & nodes[b] & nodes[c]

    print(f"{a:5s} {b:5s} {c:5s}: {len(inter):,}")

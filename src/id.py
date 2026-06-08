from itertools import combinations
from pathlib import Path

import networkx as nx
import pandas as pd

# Define paths
ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"

# Add FAFB here; ensure your path is correct
FILES = {
    "banc": DATA / "banc_626_edge_list.csv",
    "fafb": DATA / "fafb_783_edge_list.csv",
    "manc": DATA / "manc_1.2.1_edge_list.csv",
    "maol": DATA / "maol_1.1_edge_list.csv",
    "mcns": DATA / "mcns_0.9_edge_list.csv",
}

graphs = {}
nodes = {}

# 1. Load Data
for name, fn in FILES.items():
    if not fn.exists():
        print(f"Skipping {name}: File not found")
        continue

    print(f"Loading {name}...")
    df = pd.read_csv(fn)

    # Standardize column access
    src = df.iloc[:, 0].astype("int64")
    dst = df.iloc[:, 1].astype("int64")

    graphs[name] = set(zip(src, dst))
    nodes[name] = set(src) | set(dst)
    print(f"  nodes={len(nodes[name]):,} edges={len(graphs[name]):,}")

# 2. Check Intersections
print("\n--- NODE INTERSECTIONS ---")
for r in [2, 3]:
    print(f"\n{r}-WAY INTERSECTIONS:")
    for combo in combinations(FILES.keys(), r):
        common = set.intersection(*[nodes[name] for name in combo if name in nodes])
        print(f"{' '.join(combo):20s}: {len(common):,}")


# 3. Topological Discordance Check (Verification of ID meaning)
# We test MANC and MCNS because they share 19k+ IDs
def check_id_integrity(name1, name2):
    if name1 not in graphs or name2 not in graphs:
        return

    common = nodes[name1] & nodes[name2]
    # Induced edges for shared nodes
    ind1 = {(u, v) for (u, v) in graphs[name1] if u in common and v in common}
    ind2 = {(u, v) for (u, v) in graphs[name2] if u in common and v in common}

    shared_edges = ind1 & ind2
    score = len(shared_edges) / max(len(ind1), len(ind2), 1)

    print(f"\n--- ID INTEGRITY CHECK ({name1} vs {name2}) ---")
    print(f"Shared Nodes: {len(common):,}")
    print(f"Wiring Overlap Score: {score:.4f}")
    if score < 0.5:
        print(
            "RESULT: Low wiring overlap. IDs are likely structural indices, NOT biological IDs."
        )
    else:
        print("RESULT: High wiring overlap. IDs may represent biological homology.")


check_id_integrity("manc", "mcns")

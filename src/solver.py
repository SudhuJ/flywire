"""
Maximum Common Induced Subgraph (MCIS) solver.
Uses precomputed adjacency lists for fast subgraph queries.
"""

from collections import defaultdict
from pathlib import Path
import csv
import sys
import time


ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"

FILES = {
    "banc": DATA / "banc_626_edge_list.csv",
    "fafb": DATA / "fafb_783_edge_list.csv",
    "manc": DATA / "manc_1.2.1_edge_list.csv",
    "maol": DATA / "maol_1.1_edge_list.csv",
    "mcns": DATA / "mcns_0.9_edge_list.csv",
}


def load_graph(name):
    """Load graph and return (nodes_set, in_deg, out_deg, out_adj, in_adj, edge_set)."""
    import pandas as pd
    print(f"  Loading {name}...", end=" ", flush=True)
    fn = FILES[name]
    df = pd.read_csv(fn)
    src = df.iloc[:, 0].astype("int64")
    dst = df.iloc[:, 1].astype("int64")

    in_deg = defaultdict(int)
    out_deg = defaultdict(int)
    out_adj = defaultdict(set)
    in_adj = defaultdict(set)
    edge_set = set()
    nodes = set()

    for s, d in zip(src, dst):
        edge_set.add((s, d))
        out_deg[s] += 1
        in_deg[d] += 1
        out_adj[s].add(d)
        in_adj[d].add(s)
        nodes.add(s)
        nodes.add(d)

    print(f"{len(nodes):,} nodes, {len(edge_set):,} edges")
    return nodes, dict(in_deg), dict(out_deg), out_adj, in_adj, edge_set


def induced_edges_for_set(edge_set, node_set):
    """Get edges with both endpoints in node_set. Uses full edge scan (once per graph)."""
    s = set(node_set)
    e = set()
    for u, v in edge_set:
        if u in s and v in s:
            e.add((u, v))
    return e


def get_induced_edges_fast(out_adj, in_adj, node_set):
    """Get induced edges for a node set using adjacency (fast for small sets)."""
    s = set(node_set)
    e = set()
    for v in node_set:
        for t in out_adj.get(v, set()):
            if t in s:
                e.add((v, t))
    return e


def count_induced_fast(out_adj, node_set):
    """Count induced edges using adjacency."""
    s = set(node_set)
    c = 0
    for v in node_set:
        for t in out_adj.get(v, set()):
            if t in s:
                c += 1
    return c


def induced_is_isomorphic_fast(out_adj1, in_adj1, out_adj2, in_adj2, nodes1, nodes2):
    """Check isomorphism using fast edge extraction."""
    if len(nodes1) != len(nodes2):
        return False, None
    e1 = get_induced_edges_fast(out_adj1, in_adj1, nodes1)
    e2 = get_induced_edges_fast(out_adj2, in_adj2, nodes2)
    if len(e1) != len(e2):
        return False, None
    if len(e1) == 0:
        return True, dict(zip(nodes1, nodes2))
    import networkx as nx
    G1 = nx.DiGraph()
    G1.add_nodes_from(nodes1)
    G1.add_edges_from(e1)
    G2 = nx.DiGraph()
    G2.add_nodes_from(nodes2)
    G2.add_edges_from(e2)
    matcher = nx.isomorphism.DiGraphMatcher(G1, G2)
    if matcher.is_isomorphic():
        return True, next(matcher.isomorphisms_iter())
    return False, None


def solve_triple(name1, name2, name3):
    print(f"\n{'='*60}")
    print(f"  Triple: {name1} x {name2} x {name3}")
    print(f"{'='*60}")
    t0 = time.time()

    nodes1, in1, out1, oa1, ia1, es1 = load_graph(name1)
    nodes2, in2, out2, oa2, ia2, es2 = load_graph(name2)
    nodes3, in3, out3, oa3, ia3, es3 = load_graph(name3)
    print(f"  Loaded in {time.time()-t0:.1f}s", flush=True)

    # ---- STRATEGY A: in_deg=0 nodes (independent set) ----
    in0_1 = [v for v in nodes1 if in1.get(v, 0) == 0]
    in0_2 = [v for v in nodes2 if in2.get(v, 0) == 0]
    in0_3 = [v for v in nodes3 if in3.get(v, 0) == 0]
    k_in0 = min(len(in0_1), len(in0_2), len(in0_3))
    print(f"  in_deg=0: ({len(in0_1):,}, {len(in0_2):,}, {len(in0_3):,}) → min={k_in0:,}", flush=True)

    chosen1 = in0_1[:k_in0]
    chosen2 = in0_2[:k_in0]
    chosen3 = in0_3[:k_in0]

    e1 = count_induced_fast(oa1, chosen1)
    assert e1 == 0, "in_deg=0 nodes should have no induced edges"

    best_table = list(zip(chosen1, chosen2, chosen3))
    best_size = k_in0
    print(f"  ✓ base match: {best_size:,} neurons", flush=True)

    # ---- Try adding out_deg=0 nodes (safe selection) ----
    # Only select out_deg=0 nodes that don't receive edges from chosen in_deg=0 nodes
    def safe_out0(chosen, out0_candidates, out_adj):
        targeted = set()
        for v in chosen:
            for t in out_adj.get(v, set()):
                if t in out0_candidates:
                    targeted.add(t)
        return [v for v in out0_candidates if v not in targeted]

    out0_1 = [v for v in nodes1 if out1.get(v, 0) == 0 and v not in set(chosen1)]
    out0_2 = [v for v in nodes2 if out2.get(v, 0) == 0 and v not in set(chosen2)]
    out0_3 = [v for v in nodes3 if out3.get(v, 0) == 0 and v not in set(chosen3)]

    safe1 = safe_out0(chosen1, out0_1, oa1)
    safe2 = safe_out0(chosen2, out0_2, oa2)
    safe3 = safe_out0(chosen3, out0_3, oa3)
    k_extra = min(len(safe1), len(safe2), len(safe3))
    print(f"  safe out_deg=0 candidates: ({len(safe1)}, {len(safe2)}, {len(safe3)}) → {k_extra}", flush=True)

    if k_extra > 0:
        c1 = chosen1 + safe1[:k_extra]
        c2 = chosen2 + safe2[:k_extra]
        c3 = chosen3 + safe3[:k_extra]

        ec1 = count_induced_fast(oa1, c1)
        ec2 = count_induced_fast(oa2, c2)
        ec3 = count_induced_fast(oa3, c3)

        if ec1 == ec2 == ec3:
            if ec1 == 0:
                table = list(zip(c1, c2, c3))
                best_size = len(table)
                best_table = table
                print(f"  ✓ +safe out_deg=0 (edgeless): {best_size:,}", flush=True)
            else:
                ok, m = induced_is_isomorphic_fast(oa1, ia1, oa2, ia2, c1, c2)
                if ok:
                    ok2, m2 = induced_is_isomorphic_fast(oa1, ia1, oa3, ia3, c1, c3)
                    if ok2:
                        table = [(v1, m[v1], m2[v1]) for v1 in c1]
                        best_size = len(table)
                        best_table = table
                        print(f"  ✓ +safe out_deg=0 (VF2): {best_size:,}", flush=True)
                    else:
                        print(f"  ✗ +safe out_deg=0: G1≄G3", flush=True)
                else:
                    print(f"  ✗ +safe out_deg=0: G1≄G2", flush=True)
        else:
            print(f"  ✗ +safe out_deg=0: edge cnt mismatch ({ec1},{ec2},{ec3})", flush=True)

    # ---- Try adding non-zero-edge classes ----
    print(f"  Scanning non-zero-edge classes...", flush=True)

    # Build degree groups for non-zero-edge matching only
    def make_groups(nodes, in_d, out_d):
        g = defaultdict(list)
        for v in nodes:
            g[(in_d.get(v, 0), out_d.get(v, 0))].append(v)
        return g

    groups1 = make_groups(nodes1, in1, out1)
    groups2 = make_groups(nodes2, in2, out2)
    groups3 = make_groups(nodes3, in3, out3)
    shared_pairs = set(groups1.keys()) & set(groups2.keys()) & set(groups3.keys())

    nonzero_tables = []
    count_checked = 0
    for dp in sorted(shared_pairs, key=lambda d: -len(groups1[d])):
        in_d, out_d = dp
        if in_d == 0 or out_d == 0:
            continue
        n1 = groups1[dp]
        n2 = groups2[dp]
        n3 = groups3[dp]
        k = len(n1)
        if len(n2) != k or len(n3) != k:
            continue
        if k < 1:
            continue

        count_checked += 1
        ok, m12 = induced_is_isomorphic_fast(oa1, ia1, oa2, ia2, n1, n2)
        if not ok:
            continue
        ok2, m13 = induced_is_isomorphic_fast(oa1, ia1, oa3, ia3, n1, n3)
        if not ok2:
            continue
        nonzero_tables.append([(v1, m12[v1], m13[v1]) for v1 in n1])

        if len(nonzero_tables) % 20 == 0:
            print(f"    ...found {len(nonzero_tables)} non-zero classes so far", flush=True)

    total_nz = sum(len(t) for t in nonzero_tables)
    print(f"  Non-zero classes: {len(nonzero_tables)} matched, {total_nz:,} nodes ({count_checked} checked)", flush=True)

    if nonzero_tables:
        try1 = [r[0] for r in best_table] + [r[0] for t in nonzero_tables for r in t]
        try2 = [r[1] for r in best_table] + [r[1] for t in nonzero_tables for r in t]
        try3 = [r[2] for r in best_table] + [r[2] for t in nonzero_tables for r in t]

        ok, m12 = induced_is_isomorphic_fast(oa1, ia1, oa2, ia2, try1, try2)
        if ok:
            ok2, m13 = induced_is_isomorphic_fast(oa1, ia1, oa3, ia3, try1, try3)
            if ok2:
                ft = [(v1, m12[v1], m13[v1]) for v1 in try1]
                if len(ft) > best_size:
                    best_size = len(ft)
                    best_table = ft
                    print(f"  ✓ +non-zero: {best_size:,}", flush=True)

    print(f"\n  ★ Final result: {best_size:,} neurons", flush=True)
    return best_table, name1, name2, name3


def write_solution(table, name1, name2, name3, output_path):
    with open(output_path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow([name1, name2, name3])
        for r in table:
            writer.writerow(r)
    print(f"  Solution written to {output_path}")


if __name__ == "__main__":
    names = ["banc", "fafb", "mcns"]
    if len(sys.argv) > 3:
        names = [sys.argv[1], sys.argv[2], sys.argv[3]]

    result = solve_triple(*names)
    if result is not None:
        table, n1, n2, n3 = result
        out = ROOT / f"solution_{n1}_{n2}_{n3}.csv"
        write_solution(table, n1, n2, n3, out)

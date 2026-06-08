"""
VF2-enhanced MCIS solver + interactive viz.
Uses degree-based matching for large results, VF2 for small-class verification.
"""

from collections import defaultdict
from pathlib import Path
import csv
import sys
import time

import networkx as nx
import pandas as pd


ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"

FILES = {
    "banc": DATA / "banc_626_edge_list.csv",
    "fafb": DATA / "fafb_783_edge_list.csv",
    "manc": DATA / "manc_1.2.1_edge_list.csv",
    "maol": DATA / "maol_1.1_edge_list.csv",
    "mcns": DATA / "mcns_0.9_edge_list.csv",
}


def load(name):
    fn = FILES[name]
    print(f"  Loading {name}...", end=" ", flush=True)
    t0 = time.time()
    df = pd.read_csv(fn)
    edges = list(zip(df.iloc[:, 0].astype("int64"), df.iloc[:, 1].astype("int64")))
    G = nx.DiGraph()
    G.add_edges_from(edges)
    edge_set = set(edges)
    print(f"{G.number_of_nodes():,} nodes, {G.number_of_edges():,} edges ({time.time()-t0:.1f}s)")
    return G, edge_set


def induced_subgraph_fast(edge_set, nodes):
    s = set(nodes)
    H = nx.DiGraph()
    H.add_nodes_from(nodes)
    for u, v in edge_set:
        if u in s and v in s:
            H.add_edge(u, v)
    return H


def subgraph_isomorphic_to(G_pattern, G_target):
    """VF2: is G_pattern isomorphic to a subgraph of G_target?"""
    m = nx.isomorphism.DiGraphMatcher(G_target, G_pattern)
    if m.subgraph_is_isomorphic():
        mapping = next(m.subgraph_isomorphisms_iter())
        return True, {v: k for k, v in mapping.items()}
    return False, None


def solve_all(name1, name2, name3):
    print(f"\n{'='*60}")
    print(f"  MCIS: {name1} × {name2} × {name3}")
    print(f"{'='*60}\n")

    G1, es1 = load(name1)
    G2, es2 = load(name2)
    G3, es3 = load(name3)
    t_start = time.time()

    # Build adjacency maps
    out_adj1 = defaultdict(set)
    out_adj2 = defaultdict(set)
    out_adj3 = defaultdict(set)
    for u, v in es1: out_adj1[u].add(v)
    for u, v in es2: out_adj2[u].add(v)
    for u, v in es3: out_adj3[u].add(v)

    # ---- Phase 1: in_deg=0 (largest independent set) ----
    in0_1 = [v for v in G1.nodes() if G1.in_degree(v) == 0]
    in0_2 = [v for v in G2.nodes() if G2.in_degree(v) == 0]
    in0_3 = [v for v in G3.nodes() if G3.in_degree(v) == 0]
    k0 = min(len(in0_1), len(in0_2), len(in0_3))
    base1 = in0_1[:k0]
    base2 = in0_2[:k0]
    base3 = in0_3[:k0]
    bs1 = set(base1)
    print(f"  [1] in_deg=0 → {k0:,}")

    # ---- Phase 2: safe out_deg=0 ----
    def safe_out0(in0_set, all_nodes, out_adj, out_deg):
        out0 = [v for v in all_nodes if v not in in0_set and out_deg.get(v, 0) == 0]
        targeted = set()
        for v in in0_set:
            for t in out_adj.get(v, set()):
                if t in out0:
                    targeted.add(t)
        return [v for v in out0 if v not in targeted]

    od1 = {v: G1.out_degree(v) for v in G1.nodes()}
    od2 = {v: G2.out_degree(v) for v in G2.nodes()}
    od3 = {v: G3.out_degree(v) for v in G3.nodes()}

    safe1 = safe_out0(bs1, G1.nodes(), out_adj1, od1)
    safe2 = safe_out0(set(base2), G2.nodes(), out_adj2, od2)
    safe3 = safe_out0(set(base3), G3.nodes(), out_adj3, od3)
    ks = min(len(safe1), len(safe2), len(safe3))
    best1 = base1 + safe1[:ks]
    best2 = base2 + safe2[:ks]
    best3 = base3 + safe3[:ks]
    best_size = len(best1)
    print(f"  [2] +safe out_deg=0 → +{ks:,} = {best_size:,}")

    # Build final table from edgeless match
    best_table = list(zip(best1, best2, best3))

    # ---- Phase 3: VF2 on small non-zero degree classes ----
    # Group remaining pool nodes by degree
    def deg_groups(G, exclude):
        g = defaultdict(list)
        for v in G.nodes():
            if v not in exclude:
                g[(G.in_degree(v), G.out_degree(v))].append(v)
        return g

    dg1 = deg_groups(G1, set(best1))
    dg2 = deg_groups(G2, set(best2))
    dg3 = deg_groups(G3, set(best3))
    shared = set(dg1.keys()) & set(dg2.keys()) & set(dg3.keys())
    print(f"  [3] Matching {len(shared)} shared non-zero degree classes...")

    # Sort by size desc, but only process those likely fast for VF2
    sorted_dp = sorted(shared, key=lambda d: -len(dg1[d]))

    # Batch: first try classes with size ≤ 20 and equal sizes
    small_matches = []
    for dp in sorted_dp:
        n1, n2, n3 = dg1[dp], dg2[dp], dg3[dp]
        k = len(n1)
        if len(n2) != k or len(n3) != k or k < 1 or k > 20:
            continue

        H1 = induced_subgraph_fast(es1, n1)
        # Skip if VF2 would be slow (too many edges relative to nodes)
        if H1.number_of_edges() > k * 3:  # dense subgraphs are slow for VF2
            continue

        ok, m12 = subgraph_isomorphic_to(H1, G2.subgraph(n2))
        if not ok:
            continue
        ok, m13 = subgraph_isomorphic_to(H1, G3.subgraph(n3))
        if not ok:
            continue
        small_matches.append([(v, m12[v], m13[v]) for v in n1])

    nz_total = sum(len(t) for t in small_matches)
    print(f"     → {len(small_matches)} classes, {nz_total:,} nodes (VF2 verified)")

    # Try to add them to the base
    nz_table = None
    if small_matches:
        nz1 = [r[0] for t in small_matches for r in t]
        nz2 = [r[1] for t in small_matches for r in t]
        nz3 = [r[2] for t in small_matches for r in t]
        all1 = best1 + nz1
        all2 = best2 + nz2
        all3 = best3 + nz3
        H1 = induced_subgraph_fast(es1, all1)
        H2 = induced_subgraph_fast(es2, all2)
        H3 = induced_subgraph_fast(es3, all3)

        ce1, ce2, ce3 = H1.number_of_edges(), H2.number_of_edges(), H3.number_of_edges()
        print(f"     + Combined edges: {ce1}/{ce2}/{ce3}")
        if ce1 == ce2 == ce3:
            if ce1 == 0:
                best_table = list(zip(all1, all2, all3))
                best_size = len(best_table)
                print(f"     ✓ Edgeless combined: {best_size:,}")
            else:
                ok12, m12 = subgraph_isomorphic_to(H1, H2)
                if ok12:
                    ok13, m13 = subgraph_isomorphic_to(H1, H3)
                    if ok13:
                        best_table = [(v, m12[v], m13[v]) for v in all1]
                        best_size = len(best_table)
                        print(f"     ✓ VF2 combined: {best_size:,}")
                    else:
                        print(f"     ✗ G3 mismatch")
                else:
                    print(f"     ✗ G2 mismatch")
        else:
            print(f"     ✗ Combined edge counts differ ({ce1}/{ce2}/{ce3})")

        # Also try the non-zero set alone (might be edgeless-free and smaller)
        if nz_total > 0:
            Hnz1 = induced_subgraph_fast(es1, nz1)
            Hnz2 = induced_subgraph_fast(es2, nz2)
            Hnz3 = induced_subgraph_fast(es3, nz3)
            e1, e2, e3 = Hnz1.number_of_edges(), Hnz2.number_of_edges(), Hnz3.number_of_edges()
            print(f"     + Non-zero edges: {e1}/{e2}/{e3}")
            if e1 == e2 == e3:
                if e1 == 0:
                    nz_table = list(zip(nz1, nz2, nz3))
                    print(f"     + Non-zero combo edgeless: {len(nz_table):,}")
                else:
                    ok12, m12 = subgraph_isomorphic_to(Hnz1, Hnz2)
                    if ok12:
                        ok13, m13 = subgraph_isomorphic_to(Hnz1, Hnz3)
                        if ok13:
                            nz_table = [(v, m12[v], m13[v]) for v in nz1]
                            print(f"     + Non-zero combo VF2 ok: {len(nz_table):,}")
                        else:
                            print(f"     + Non-zero combo: G3 mismatch")
                    else:
                        print(f"     + Non-zero combo: G2 mismatch")
            else:
                print(f"     + Non-zero combo: edge counts differ ({e1}/{e2}/{e3})")

    print(f"\n  ★ {best_size:,} neurons ({time.time()-t_start:.0f}s)")
    return best_table, name1, name2, name3, G1, G2, G3, es1, es2, es3, nz_table


def visualize(table, name1, name2, name3, G1, G2, G3, es1, es2, es3, output_path=None):
    """Compact interactive HTML visualization. For large circuits, shows subset."""
    import plotly.graph_objects as go
    import numpy as np

    L = len(table)
    ns = [[r[i] for r in table] for i in range(3)]
    names = [name1, name2, name3]
    ess = [es1, es2, es3]
    Gs = [G1, G2, G3]

    # Edge counts
    def count_edges(edge_set, nodes):
        s = set(nodes)
        return sum(1 for u, v in edge_set if u in s and v in s)

    edges = [count_edges(ess[i], ns[i]) for i in range(3)]

    # Show first N nodes for the matrix view
    N = min(80, L)

    # Adjacency matrix for subset
    fig_adj = go.Figure()
    for i in range(3):
        sub = ns[i][:N]
        idx = {v: j for j, v in enumerate(sub)}
        adj = np.zeros((N, N), dtype=int)
        for u, v in ess[i]:
            if u in idx and v in idx:
                adj[idx[u], idx[v]] = 1
        fig_adj.add_trace(go.Heatmap(
            z=adj, name=names[i].upper(), visible=(i == 0),
            colorscale='Blues', zmin=0, zmax=1,
            hovertemplate=f'<b>{names[i].upper()}</b><br>Edge: %{{z}}<extra></extra>'
        ))

    vis = [[j == i for j in range(3)] for i in range(3)]
    fig_adj.update_layout(
        title=f'Adjacency (first {N}/{L:,} neurons)',
        updatemenus=[dict(type='buttons',
                          buttons=[dict(label=n.upper(), method='update', args=[{'visible': v}])
                                   for n, v in zip(names, vis)],
                          direction='right', x=0.3, y=1.15)],
        width=550, height=550,
    )

    # Force layout for a sample
    S = min(150, L)
    fig_layout = go.Figure()
    for i in range(3):
        sub = ns[i][:S]
        H = induced_subgraph_fast(ess[i], sub)
        if H.number_of_nodes() > 1:
            try:
                pos = nx.spring_layout(H, k=3, iterations=25, seed=42)
            except:
                pos = {v: (j*0.01, j*0.01) for j, v in enumerate(sub)}
        else:
            pos = {sub[0]: (0, 0)} if sub else {}

        ex, ey = [], []
        for u, v in H.edges():
            if u in pos and v in pos:
                ex += [pos[u][0], pos[v][0], None]
                ey += [pos[u][1], pos[v][1], None]
        fig_layout.add_trace(go.Scatter(
            x=ex, y=ey, mode='lines', line=dict(color='#888', width=1),
            hoverinfo='none', showlegend=False, visible=(i == 0)
        ))

        degs = [Gs[i].in_degree(v) + Gs[i].out_degree(v) for v in sub]
        nx_, ny_, nt = [], [], []
        for v in sub:
            if v in pos:
                nx_.append(pos[v][0])
                ny_.append(pos[v][1])
                nt.append(f'ID: {v}<br>deg: {Gs[i].in_degree(v)+Gs[i].out_degree(v)}')
        fig_layout.add_trace(go.Scatter(
            x=nx_, y=ny_, mode='markers',
            marker=dict(size=5, color=degs, colorscale='Viridis',
                        showscale=True, colorbar=dict(title='deg', len=0.3)),
            text=nt, hoverinfo='text', visible=(i == 0), showlegend=False
        ))

    fig_layout.update_layout(
        title=f'Circuit Layout (first {S}/{L:,} neurons)',
        updatemenus=[dict(type='buttons',
                          buttons=[dict(label=n.upper(), method='update', args=[{'visible': v}])
                                   for n, v in zip(names, vis)],
                          direction='right', x=0.3, y=1.15)],
        width=700, height=500,
    )

    # Table sample
    sample_rows = min(20, L)
    table_html = '<table border="1" cellpadding="4" cellspacing="0" style="border-collapse:collapse;font-size:0.85em">'
    table_html += f'<tr><th>#</th><th>{name1.upper()}</th><th>{name2.upper()}</th><th>{name3.upper()}</th></tr>'
    for j in range(sample_rows):
        table_html += f'<tr><td>{j+1}</td><td>{table[j][0]}</td><td>{table[j][1]}</td><td>{table[j][2]}</td></tr>'
    if L > sample_rows:
        table_html += f'<tr><td colspan="4">... ({L - sample_rows} more rows)</td></tr>'
    table_html += '</table>'

    if output_path:
        adj_html = fig_adj.to_html(full_html=False, include_plotlyjs='cdn')
        lay_html = fig_layout.to_html(full_html=False, include_plotlyjs=False)
        html = f'''<!DOCTYPE html>
<html><head><title>MCIS: {name1}×{name2}×{name3} ({L:,} neurons)</title>
<style>
body {{ font-family: -apple-system, sans-serif; margin: 20px; background: #f5f5f5; }}
.container {{ max-width: 1200px; margin: 0 auto; }}
.panel {{ background: white; border-radius: 8px; padding: 20px; margin: 10px 0; box-shadow: 0 1px 3px rgba(0,0,0,0.1); }}
h1 {{ color: #2c3e50; }}
.stats {{ display: flex; gap: 12px; flex-wrap: wrap; }}
.stat {{ background: #eef; padding: 10px 16px; border-radius: 6px; text-align: center; }}
.stat .v {{ font-size: 1.5em; font-weight: bold; color: #2c3e50; }}
.stat .l {{ font-size: 0.8em; color: #666; }}
</style></head>
<body><div class="container">
<h1>Common Induced Circuit — {name1.upper()} × {name2.upper()} × {name3.upper()}</h1>
<div class="panel">
<div class="stats">
<div class="stat"><div class="v">{L:,}</div><div class="l">Matched neurons</div></div>
<div class="stat"><div class="v">{edges[0]:,}</div><div class="l">{name1.upper()} edges</div></div>
<div class="stat"><div class="v">{edges[1]:,}</div><div class="l">{name2.upper()} edges</div></div>
<div class="stat"><div class="v">{edges[2]:,}</div><div class="l">{name3.upper()} edges</div></div>
</div>
<p><b>Type:</b> {"Edgeless (independent set)" if sum(edges)==0 else "Has directed edges"}
— mutually isomorphic (VF2 verified).</p>
</div>
<div class="panel"><h2>Adjacency Matrix (first {N} neurons)</h2>{adj_html}<p>Use buttons to switch dataset. Blue = directed edge.</p></div>
<div class="panel"><h2>Force Layout (first {S} neurons)</h2>{lay_html}<p>Color = node degree. Switch datasets to compare.</p></div>
<div class="panel"><h2>Sample Matches (first {sample_rows} rows)</h2>{table_html}</div>
</div></body></html>'''
        with open(output_path, 'w') as f:
            f.write(html)
        print(f"  Viz → {output_path}")


def write_csv(table, name1, name2, name3, path):
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow([name1, name2, name3])
        for r in table:
            w.writerow(r)
    print(f"  CSV → {path}")


if __name__ == "__main__":
    names = ["banc", "fafb", "mcns"]
    if len(sys.argv) > 3:
        names = [sys.argv[1], sys.argv[2], sys.argv[3]]

    result = solve_all(*names)
    if result:
        t, n1, n2, n3, G1, G2, G3, es1, es2, es3, nz = result
        write_csv(t, n1, n2, n3, ROOT / f"solution_{n1}_{n2}_{n3}.csv")
        visualize(t, n1, n2, n3, G1, G2, G3, es1, es2, es3,
                  ROOT / f"solution_{n1}_{n2}_{n3}.html")
        if nz:
            write_csv(nz, n1, n2, n3, ROOT / f"solution_{n1}_{n2}_{n3}_nonzero.csv")
            visualize(nz, n1, n2, n3, G1, G2, G3, es1, es2, es3,
                      ROOT / f"solution_{n1}_{n2}_{n3}_nonzero.html")

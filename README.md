# FlyWire MCIS — Maximum Common Induced Subgraph Across Connectomic Datasets

## Result

Common induced circuit across **BANC, FAFB, and MCNS**: **3,686 matched neurons** forming an edgeless subgraph (all nodes have in-degree 0 or out-degree 0 in all three graphs).

## Datasets

| Name | Nodes | Edges | ID type | Source |
|------|-------|-------|---------|--------|
| BANC | 112,885 | 2,676,592 | FlyWire (7.2e17) | Whole-brain EM |
| FAFB | 138,584 | 3,732,460 | FlyWire (7.2e17) | Full Adult Fly Brain |
| MCNS | 165,820 | 6,239,112 | Small int | — |

MANC and MAOL were excluded because their higher average degree (224 vs ~27) and sparser node overlap produce at most ~775 matched neurons in any triple.

## Approach

### Problem statement
Find the largest set of neuron-to-neuron correspondences across three directed graphs such that the induced subgraph is identically isomorphic (edge directions preserved) in all three. Node IDs are arbitrary per dataset with no cross-ID mapping available, so matching must rely purely on **graph topology**.

### Strategy

**Phase 1 — Degree-pair filtering.**
Pre-compute `(in_degree, out_degree)` for every node. Any isomorphism preserves degree pairs, so we only consider nodes that share a common degree pair across all three graphs. This reduces the candidate space from ~400k total nodes to ~105k shared-degree-pair nodes.

**Phase 2 — Edgeless match (bulk).**
Nodes with `in_deg = 0` across all three datasets are guaranteed to form trivially isomorphic subgraphs (no induced edges, so any bijection works). The same holds for `out_deg = 0` nodes that are not targeted by any matched `in_deg = 0` node. We take the **intersection** of each degree-0 set across the three graphs, yielding **2,793 + 893 = 3,686** nodes. This is the largest verifiable match because any edge present in one graph would need a corresponding edge in the others.

**Phase 3 — VF2 for non-zero degree classes.**
For degree pairs where all three graphs have the same small class size (≤20 nodes) and low edge density, we run NetworkX VF2 subgraph isomorphism pairwise to verify the match. 371 such classes (484 nodes) pass. However, edges **between** classes are not preserved across datasets, so these cannot be merged with the bulk edgeless set.

### Why VF2 is limited
NetworkX's VF2 implementation is pure Python and times out on subgraphs larger than ~200 nodes or with >3×node_count edges. Only small, sparse degree classes are tractable.

### Reproducing

```bash
pip install networkx numpy plotly
python src/solver_vf2.py      # defaults: banc fafb mcns
python src/solver_vf2.py <a> <b> <c>   # any triple
```

Outputs `network.csv` (3-col match table) and `solution_*.html` (interactive visualization).

To run all 10 triples:
```bash
python src/run_all.py
```

## Files

- `network.csv` — Best match table (banc × fafb × mcns, 3,686 rows)
- `solution_banc_fafb_mcns.html` — Interactive plotly visualization
- `src/solver_vf2.py` — Main solver with VF2 integration
- `src/solver.py` — Lightweight degree-based MCIS solver
- `src/run_all.py` — Batch runner for all triples
- `src/id.py` — Initial ID intersection analysis

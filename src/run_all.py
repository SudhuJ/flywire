"""Run MCIS solver on all 10 triples and find the global best."""
from itertools import combinations
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
from solver import solve_triple, write_solution

NAMES = ["banc", "fafb", "manc", "maol", "mcns"]
RESULTS = []

for triple in combinations(NAMES, 3):
    t0 = time.time()
    try:
        result = solve_triple(*triple)
        elapsed = time.time() - t0
        if result is not None:
            table, n1, n2, n3 = result
            size = len(table)
            RESULTS.append((size, triple, table, elapsed))
            print(f"\n  ★ {triple}: {size:,} neurons ({elapsed:.0f}s)\n")
            # Write individual solution
            out = ROOT / f"solution_{n1}_{n2}_{n3}.csv"
            write_solution(table, n1, n2, n3, out)
        else:
            print(f"\n  ✗ {triple}: No solution ({elapsed:.0f}s)\n")
    except Exception as e:
        print(f"\n  ✗ {triple}: Error: {e}\n")

# Report global best
print("\n" + "="*60)
print("GLOBAL RESULTS")
print("="*60)
RESULTS.sort(key=lambda x: -x[0])
for size, triple, table, elapsed in RESULTS:
    print(f"  {size:>6,} neurons | {' '.join(triple):20s} | {elapsed:.0f}s")

if RESULTS:
    best_size, best_triple, best_table, _ = RESULTS[0]
    print(f"\n★ GLOBAL BEST: {best_triple} with {best_size:,} neurons")
    out = ROOT / "solution_best.csv"
    write_solution(best_table, *best_triple, out)
    print(f"\nBest solution written to {out}")

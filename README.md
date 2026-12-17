# Minimum Vertex Cover — fast exact solver

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Luis-00004/vertex-cover-20261217/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Luis-00004/vertex-cover-20261217/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover size for graphs with up to 40 vertices,
in pure Python 3 (standard library only, no network). `main.py` reads
the single `<id>.in` file in `/input/` and writes one integer per
graph to `/output/<id>.out`.

## Method

Kernelization plus a bounded search tree, with two switches that the
benchmarks below justify:

1. **Components first.** Isolated vertices need no cover; each
   connected component is solved separately (bipartition colouring
   rides along on the component BFS).
2. **Bipartite components** are solved exactly by König's theorem:
   minimum vertex cover = maximum matching (greedy matching plus
   augmenting paths).
3. **Sparse components** (average degree below ~4.6) use
   branch-and-reduce on integer bitmasks:
   - degree-1 reduction — some optimum takes the neighbour;
   - degree-2 triangle reduction — some optimum takes both neighbours;
   - degree-2 **folding** — fold a degree-2 vertex and its two
     non-adjacent neighbours into one vertex; the cover size grows
     by exactly one;
   - component splitting and memoisation on the active-vertex mask;
   - bounded search branching on a maximum-degree vertex `v`
     (`v` in the cover versus all neighbours of `v` in the cover),
     with a greedy upper bound as the budget, an edge-count lower
     bound, and a maximal-matching lower bound when close to budget.
4. **Denser components** switch to the complement: a minimum vertex
   cover is the complement of a maximum independent set, i.e. a
   maximum clique in the complement graph, solved by bitset
   branch-and-bound with greedy colouring bounds (Tomita/BBMC style),
   relabelling vertices by degree first.

## Verify and benchmark

```sh
python3 verify.py   # brute-force checks, prints PASS + counts
python3 bench.py    # fixed-seed benchmark vs the simple branch baseline
```

`verify.py` checks the sample (C5=3, K4=3, P4=2), edge cases
(empty N=40, K40, C40, Petersen, duplicate edges, …), structured
families (cycles, paths, crowns, Mycielski, complete multipartite,
pendant paths), and hundreds of fixed-seed random graphs with
n ≤ 16 (including bipartite, regular-ish, trees and planted covers)
against brute-force subset enumeration.

`bench.py` compares against a reference-style maximum-independent-set
branch (take any degree ≤ 1 vertex, otherwise branch on a
maximum-degree vertex in/out; answer N − |MIS|) on 38 graphs of
N = 40 per regime, asserting both solvers agree on every graph.

Measured on the development machine (totals for 38 graphs per regime;
absolute times vary by hardware, the ratios are the point):

| regime | entry ms | baseline ms | speedup |
|---|---:|---:|---:|
| random regular d=3 | 19.8 | 62.3 | 3.14× |
| random regular d=5 | 73.6 | 171.0 | 2.32× |
| random regular d=7 | 61.2 | 173.6 | 2.84× |
| random regular d=10 | 38.3 | 142.6 | 3.72× |
| random regular d=13 | 30.2 | 96.8 | 3.21× |
| sparse G(40,0.10) | 7.5 | 8.7 | 1.17× |
| sparse G(40,0.20) | 20.9 | 51.7 | 2.47× |
| medium G(40,0.35) | 20.1 | 55.9 | 2.78× |
| dense G(40,0.60) | 14.3 | 26.9 | 1.88× |
| dense G(40,0.85) | 7.1 | 13.1 | 1.85× |
| bipartite 20+20 p=0.15 | 2.8 | 4.2 | 1.50× |
| circulant jumps 4-6 | 35.5 | 86.8 | 2.45× |
| planted cover 22/40 p=0.25 | 10.3 | 18.1 | 1.77× |
| **total** | **341.5** | **911.8** | **2.67×** |

Answers agree on all 494 benchmark graphs, and `verify.py` passes
839 checks.

## License

MIT — see `LICENSE`.

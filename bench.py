"""Fixed-seed benchmark: entry solver vs a simple branch baseline.

Baseline is the reference-style maximum-independent-set branch:
take any vertex of degree <= 1 into the independent set, otherwise
branch on a maximum-degree vertex (in / out); the answer is
N - |MIS|.  Every regime uses 38 graphs with N = 40 from a fixed
seed, asserts both solvers agree on every graph, and reports total
milliseconds per regime plus the speedup.
"""

import random
import time

from main import solve_graph

SEED = 20261217
GRAPHS_PER_REGIME = 38
N = 40


def adj_of(n, edges):
    adj = [0] * n
    for u, v in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    return adj


def baseline_cover(n, adj):
    """Reference-style MIS branch: deg<=1 take, else max-degree in/out."""
    def search(mask):
        taken = 0
        while mask:
            m = mask
            v = -1
            best = -1
            leaf = -1
            while m:
                lsb = m & -m
                i = lsb.bit_length() - 1
                m ^= lsb
                d = (adj[i] & mask).bit_count()
                if d <= 1:
                    leaf = i
                    break
                if d > best:
                    best = d
                    v = i
            if leaf >= 0:
                taken += 1
                mask &= ~(1 << leaf)
                mask &= ~adj[leaf]
            else:
                break
        if not mask:
            return taken
        a = 1 + search(mask & ~(1 << v) & ~adj[v])
        b = search(mask & ~(1 << v))
        return taken + (a if a > b else b)

    return n - search((1 << n) - 1)


def random_regular(n, d, rng):
    """d-regular graph: circulant start, degree-preserving swaps."""
    edges = set()
    jumps = list(range(1, d // 2 + 1)) if d % 2 == 0 else list(range(1, (d - 1) // 2 + 1))
    for j in jumps:
        for i in range(n):
            u, v = i, (i + j) % n
            edges.add((min(u, v), max(u, v)))
    if d % 2 == 1:
        for i in range(n // 2):
            edges.add((i, i + n // 2))
    el = list(edges)
    for _ in range(400):
        i, j = rng.randrange(len(el)), rng.randrange(len(el))
        if i == j:
            continue
        a, b = el[i]
        c, dd = el[j]
        if len({a, b, c, dd}) < 4:
            continue
        if rng.random() < 0.5:
            e1, e2 = (min(a, c), max(a, c)), (min(b, dd), max(b, dd))
        else:
            e1, e2 = (min(a, dd), max(a, dd)), (min(b, c), max(b, c))
        if e1 in edges or e2 in edges:
            continue
        edges.discard(el[i])
        edges.discard(el[j])
        edges.add(e1)
        edges.add(e2)
        el[i], el[j] = e1, e2
    return list(edges)


def gnp(n, p, rng):
    return [(i, j) for i in range(n) for j in range(i + 1, n)
            if rng.random() < p]


def bipartite(rng):
    return [(i, 20 + j) for i in range(20) for j in range(20)
            if rng.random() < 0.15]


def circulant(rng):
    # Circulant with jumps 4, 5, 6 under a random relabelling.
    perm = list(range(N))
    rng.shuffle(perm)
    edges = set()
    for j in (4, 5, 6):
        for i in range(N):
            u, v = perm[i], perm[(i + j) % N]
            edges.add((min(u, v), max(u, v)))
    return list(edges)


def planted(rng):
    cover = set(rng.sample(range(N), 22))
    return [(i, j) for i in range(N) for j in range(i + 1, N)
            if (i in cover or j in cover) and rng.random() < 0.25]


def regimes(rng):
    out = []
    for d in (3, 5, 7, 10, 13):
        out.append((f"random regular d={d}",
                    [adj_of(N, random_regular(N, d, rng))
                     for _ in range(GRAPHS_PER_REGIME)]))
    out.append(("sparse G(40,0.10)",
                [adj_of(N, gnp(N, 0.10, rng)) for _ in range(GRAPHS_PER_REGIME)]))
    out.append(("sparse G(40,0.20)",
                [adj_of(N, gnp(N, 0.20, rng)) for _ in range(GRAPHS_PER_REGIME)]))
    out.append(("medium G(40,0.35)",
                [adj_of(N, gnp(N, 0.35, rng)) for _ in range(GRAPHS_PER_REGIME)]))
    out.append(("dense G(40,0.60)",
                [adj_of(N, gnp(N, 0.60, rng)) for _ in range(GRAPHS_PER_REGIME)]))
    out.append(("dense G(40,0.85)",
                [adj_of(N, gnp(N, 0.85, rng)) for _ in range(GRAPHS_PER_REGIME)]))
    out.append(("bipartite 20+20 p=0.15",
                [adj_of(N, bipartite(rng)) for _ in range(GRAPHS_PER_REGIME)]))
    out.append(("circulant jumps 4-6",
                [adj_of(N, circulant(rng)) for _ in range(GRAPHS_PER_REGIME)]))
    out.append(("planted cover 22/40 p=0.25",
                [adj_of(N, planted(rng)) for _ in range(GRAPHS_PER_REGIME)]))
    return out


def main():
    rng = random.Random(SEED)
    total_entry = 0.0
    total_base = 0.0
    print(f"{'regime':32s} {'entry ms':>10s} {'baseline ms':>12s} {'speedup':>8s}")
    for name, graphs in regimes(rng):
        t0 = time.perf_counter()
        entry = [solve_graph(N, adj) for adj in graphs]
        t_entry = time.perf_counter() - t0
        t0 = time.perf_counter()
        base = [baseline_cover(N, adj) for adj in graphs]
        t_base = time.perf_counter() - t0
        assert entry == base, f"answer mismatch in {name}: {entry} vs {base}"
        total_entry += t_entry
        total_base += t_base
        print(f"{name:32s} {t_entry * 1000:10.1f} {t_base * 1000:12.1f} "
              f"{t_base / t_entry:7.2f}x")
    print(f"{'TOTAL':32s} {total_entry * 1000:10.1f} {total_base * 1000:12.1f} "
          f"{total_base / total_entry:7.2f}x")
    print(f"answers agree on all {13 * GRAPHS_PER_REGIME} graphs")


if __name__ == "__main__":
    main()

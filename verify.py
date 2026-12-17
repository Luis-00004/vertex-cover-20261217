"""Correctness checks for main.solve_graph against brute force.

Brute force enumerates vertex subsets in increasing size and returns
the first size that covers every edge.  Covers the sample, named edge
cases, structured families (paths, cycles, crowns, trees, Petersen,
Mycielski, complete multipartite, pendant paths) and many fixed-seed
random graphs with n <= 16 across densities, including bipartite and
regular-ish graphs.  Prints PASS with counts; exits nonzero on failure.
"""

import itertools
import random
import sys

from main import solve_graph


def adj_of(n, edges):
    adj = [0] * n
    for u, v in edges:
        if u != v:
            adj[u] |= 1 << v
            adj[v] |= 1 << u
    return adj


def brute_force(n, edges):
    uniq = {(min(u, v), max(u, v)) for u, v in edges if u != v}
    for k in range(n + 1):
        for subset in itertools.combinations(range(n), k):
            chosen = set(subset)
            if all(u in chosen or v in chosen for u, v in uniq):
                return k
    return n


CHECKS = 0


def check(n, edges, expected=None, label=""):
    global CHECKS
    CHECKS += 1
    got = solve_graph(n, adj_of(n, edges))
    want = brute_force(n, edges) if expected is None else expected
    if got != want:
        print(f"FAIL {label}: n={n} edges={edges} got={got} want={want}")
        sys.exit(1)
    return got


def cycle(n):
    return [(i, (i + 1) % n) for i in range(n)]


def complete(n):
    return [(i, j) for i in range(n) for j in range(i + 1, n)]


def petersen():
    edges = cycle(5)
    edges += [(i, i + 5) for i in range(5)]
    edges += [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    return edges


def mycielski_m4():
    # Mycielski construction applied to C5: 11 vertices, triangle-free.
    edges = cycle(5)
    for i in range(5):
        edges.append((5 + i, (i + 1) % 5))
        edges.append((5 + i, (i - 1) % 5))
        edges.append((5 + i, 10))
    return edges


def crown(k):
    # Complete bipartite K_{k,k} minus a perfect matching.
    return [(i, k + j) for i in range(k) for j in range(k) if i != j]


def regularish(n, d, rng):
    """Circulant d-regular graph randomised by degree-preserving swaps."""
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
    for _ in range(200):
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


def main():
    # Sample from the statement.
    check(5, cycle(5), expected=3, label="sample C5")
    check(4, complete(4), expected=3, label="sample K4")
    check(4, [(0, 1), (1, 2), (2, 3)], expected=2, label="sample P4")

    # Named edge cases (expected values known exactly).
    check(40, [], expected=0, label="empty N=40")
    check(40, complete(40), expected=39, label="K40")
    check(40, cycle(40), expected=20, label="C40")
    check(39, cycle(39), expected=20, label="C39")
    check(10, petersen(), expected=6, label="Petersen")
    check(40, [(7, 23)], expected=1, label="single edge among isolates")
    check(1, [], expected=0, label="single isolated vertex")
    check(2, [(0, 1), (1, 0), (0, 1)], expected=1, label="duplicate edges")
    check(6, [(0, 1), (1, 0), (1, 2), (2, 1), (0, 2), (2, 0),
              (3, 4), (4, 3)], expected=3, label="duplicates + component")

    # Structured families vs brute force.
    structured = 0
    for n in range(2, 17):
        check(n, cycle(n), label=f"C{n}")
        check(n, [(i, i + 1) for i in range(n - 1)], label=f"P{n}")
        structured += 2
    for k in range(2, 9):
        check(2 * k, crown(k), label=f"crown{k}")
        structured += 1
    check(11, mycielski_m4(), label="Mycielski M4")
    structured += 1
    # Complete multipartite K_{2,3,4} and K_{5,5}.
    def multipartite(parts):
        edges, offset, groups = [], 0, []
        for size in parts:
            groups.append(list(range(offset, offset + size)))
            offset += size
        for i, g1 in enumerate(groups):
            for g2 in groups[i + 1:]:
                edges += [(u, v) for u in g1 for v in g2]
        return offset, edges
    for parts in [(2, 3, 4), (5, 5), (1, 1, 1, 1, 1), (3, 3, 3)]:
        n, edges = multipartite(parts)
        check(n, edges, label=f"multipartite{parts}")
        structured += 1
    # Hard core with pendant paths: C9 with a path of length 3 on each
    # second vertex (folding / degree-1 territory).
    edges = cycle(9)
    nxt = 9
    for root in range(0, 9, 2):
        prev = root
        for _ in range(3):
            edges.append((prev, nxt))
            prev = nxt
            nxt += 1
    check(nxt, edges, label="core+pendant paths")
    structured += 1

    # Random graphs vs brute force, fixed seeds.
    rng = random.Random(20261217)
    random_checks = 0
    for n, trials in [(10, 160), (12, 160), (14, 100), (16, 40)]:
        for t in range(trials):
            p = (0.1, 0.25, 0.4, 0.6, 0.85)[t % 5]
            edges = [(i, j) for i in range(n) for j in range(i + 1, n)
                     if rng.random() < p]
            check(n, edges, label=f"gnp n={n} p={p}")
            random_checks += 1
    # Random bipartite graphs.
    for t in range(120):
        a = rng.randint(1, 8)
        b = rng.randint(1, 8)
        p = (0.15, 0.4, 0.8)[t % 3]
        edges = [(i, a + j) for i in range(a) for j in range(b)
                 if rng.random() < p]
        check(a + b, edges, label="bipartite")
        random_checks += 1
    # Regular-ish graphs.
    for n, d in [(12, 3), (14, 3), (16, 3), (12, 4), (16, 4), (14, 5), (16, 6)]:
        for _ in range(12):
            check(n, regularish(n, d, rng), label=f"regular n={n} d={d}")
            random_checks += 1
    # Random trees (Pruefer sequences) and planted covers.
    for _ in range(60):
        n = rng.randint(2, 16)
        if n == 2:
            edges = [(0, 1)]
        else:
            prufer = [rng.randrange(n) for _ in range(n - 2)]
            degree = [1] * n
            for x in prufer:
                degree[x] += 1
            import heapq
            leaves = [i for i in range(n) if degree[i] == 1]
            heapq.heapify(leaves)
            edges = []
            for x in prufer:
                leaf = heapq.heappop(leaves)
                edges.append((leaf, x))
                degree[leaf] -= 1
                degree[x] -= 1
                if degree[x] == 1:
                    heapq.heappush(leaves, x)
            edges.append((heapq.heappop(leaves), heapq.heappop(leaves)))
        check(n, edges, label="tree")
        random_checks += 1
    for _ in range(60):
        n = 16
        cover = set(rng.sample(range(n), 7))
        edges = [(i, j) for i in range(n) for j in range(i + 1, n)
                 if (i in cover or j in cover) and rng.random() < 0.35]
        check(n, edges, label="planted")
        random_checks += 1

    print(f"PASS {CHECKS} checks "
          f"(sample+edge cases, {structured} structured, "
          f"{random_checks} random vs brute force)")


if __name__ == "__main__":
    main()

"""Exact minimum vertex cover for graphs with at most 40 vertices.

Method (kernelization + bounded search, with two proven switches):

1. Split into connected components; isolated vertices need no cover.
2. Bipartite components are solved exactly by Koenig's theorem
   (minimum vertex cover = maximum matching).
3. Sparse components go through a branch-and-reduce kernel solver:
   degree-1 reduction (take the neighbour), degree-2 triangle reduction
   (take both neighbours), degree-2 folding (fold v and its two
   non-adjacent neighbours into one vertex, cover size grows by one),
   component splitting, memoisation on the active-vertex mask, and
   bounded search branching on a maximum-degree vertex v
   (v in the cover versus all neighbours of v in the cover) with a
   maximal-matching lower bound and a greedy upper bound as budget.
4. Denser components switch to the complement: a minimum vertex cover
   is the complement of a maximum independent set, i.e. a maximum
   clique in the complement graph, solved by bitset branch-and-bound
   with greedy colouring bounds (Tomita/BBMC style).  Benchmarks
   (bench.py) show this switch wins once the average degree is
   roughly five or more, while the kernel solver wins below that.

Input/output contract: read the single ``<id>.in`` file in ``/input/``
and write one integer per graph (the exact minimum vertex cover size)
to ``/output/<id>.out``.  Python 3 standard library only, no network.
"""

import os
import sys

sys.setrecursionlimit(10000)

_BITS = tuple(1 << i for i in range(64))

# Average-degree threshold for the complement (BBMC) switch.
_BBMC_MIN_AVG_DEG = 4.6


# ----------------------------------------------------------------------
# Small bitmask helpers
# ----------------------------------------------------------------------

def _vertices(mask):
    """List of vertex indices set in ``mask``."""
    out = []
    while mask:
        lsb = mask & -mask
        out.append(lsb.bit_length() - 1)
        mask ^= lsb
    return out


def _remove(adj, mask, degs, removed):
    """Remove ``removed`` vertices from ``mask``, updating ``degs``.

    ``degs`` is a bytearray of current degrees (0 for inactive
    vertices).  Vertices that become isolated are removed as well.
    Returns ``(new_mask, low)`` where ``low`` lists vertices whose
    degree dropped to 1 or 2 (reduction candidates).
    """
    rest = mask & ~removed
    zeros = 0
    low = []
    low_append = low.append
    r = removed
    while r:
        lsb = r & -r
        u = lsb.bit_length() - 1
        r ^= lsb
        degs[u] = 0
        wbits = adj[u] & rest
        while wbits:
            lsb2 = wbits & -wbits
            w = lsb2.bit_length() - 1
            wbits ^= lsb2
            degs[w] -= 1
            if degs[w] == 0:
                zeros |= 1 << w
            elif degs[w] <= 2:
                low_append(w)
    if zeros:
        rest &= ~zeros
    return rest, low


def _matching_lb(adj, mask):
    """Size of a greedy maximal matching: a lower bound on the cover."""
    cnt = 0
    m = mask
    while m:
        v = (m & -m).bit_length() - 1
        nb = adj[v] & m
        if nb:
            cnt += 1
            m &= ~(1 << v)
            m &= ~(nb & -nb)
        else:
            m &= ~(1 << v)
    return cnt


def _component_of(adj, mask):
    """Bitmask of the connected component containing the lowest vertex."""
    first = mask & -mask
    comp = first
    frontier = first
    while frontier:
        nb = 0
        fr = frontier
        while fr:
            lsb = fr & -fr
            nb |= adj[lsb.bit_length() - 1]
            fr ^= lsb
        frontier = nb & mask & ~comp
        comp |= frontier
    return comp


def _component_and_sides(adj, mask):
    """Component of the lowest vertex, with a bipartition if one exists.

    Returns ``(component_mask, side0, side1)``; the sides are ``None``
    when the component is not bipartite.  Colouring rides along on the
    component BFS, so it costs almost nothing when it fails.
    """
    first = mask & -mask
    side = [first, 0]
    comp = first
    frontier = first
    parity = 0
    bipartite = True
    while frontier:
        nb = 0
        fr = frontier
        while fr:
            lsb = fr & -fr
            nb |= adj[lsb.bit_length() - 1]
            fr ^= lsb
        if bipartite and nb & side[parity]:
            bipartite = False
        frontier = nb & mask & ~comp
        parity ^= 1
        if bipartite:
            side[parity] |= frontier
        comp |= frontier
    if not bipartite:
        return comp, None, None
    return comp, side[0], side[1]


# ----------------------------------------------------------------------
# Bipartite components: Koenig's theorem
# ----------------------------------------------------------------------

def _bipartite_cover(adj, side0, side1, n):
    """Exact cover size of a bipartite component (maximum matching)."""
    left = _vertices(side0)
    right_mask = side1
    match_r = [-1] * n  # right vertex -> matched left vertex
    matched_right = 0
    unmatched = []
    # Greedy matching first; augment only the leftovers.
    for u in left:
        free = adj[u] & right_mask & ~matched_right
        if free:
            v = (free & -free).bit_length() - 1
            match_r[v] = u
            matched_right |= 1 << v
        else:
            unmatched.append(u)
    matching = len(left) - len(unmatched)

    def augment(u, seen):
        nb = adj[u] & right_mask
        while nb:
            lsb = nb & -nb
            v = lsb.bit_length() - 1
            nb ^= lsb
            if seen[v]:
                continue
            seen[v] = 1
            if match_r[v] < 0 or augment(match_r[v], seen):
                match_r[v] = u
                return True
        return False

    for u in unmatched:
        if augment(u, bytearray(n)):
            matching += 1
    return matching


# ----------------------------------------------------------------------
# Sparse components: kernelization + bounded search tree
# ----------------------------------------------------------------------

def _greedy_upper_bound(adj, mask, degs, vertices):
    """Cheap cover upper bounds from two vertex orderings."""
    order_desc = sorted(vertices, key=degs.__getitem__, reverse=True)
    # Greedy cover scanning high degree first: take v if it still has
    # a neighbour that has not been removed.
    remaining = mask
    cnt = 0
    for v in order_desc:
        if adj[v] & remaining & ~(1 << v):
            cnt += 1
            remaining &= ~(1 << v)
    best = cnt
    # Greedy independent set scanning low degree first; its complement
    # is a cover.
    taken = 0
    alpha = 0
    for v in reversed(order_desc):
        if not adj[v] & taken:
            alpha += 1
            taken |= 1 << v
    cover = len(vertices) - alpha
    return best if best < cover else cover


def _kernel_cover(adj, mask, degs, vertices, n):
    """Exact cover size of one sparse component via branch-and-reduce.

    ``degs`` is a bytearray of degrees inside ``mask`` (0 outside).
    The search is budget-bounded: ``search`` returns the exact cover
    size when it is below the budget, otherwise a value >= budget.
    """
    exact = {}
    lower = {}
    # The greedy upper bound is computed lazily, after the root
    # reductions have shrunk the graph (and skipped entirely when the
    # reductions solve the component on their own).
    budget_box = [None]

    def search(adj, mask, degs, budget, low, folded):
        cost = 0
        # --- kernel reductions, driven by the low-degree queue ---
        while low:
            v = low.pop()
            if not (mask >> v) & 1:
                continue
            d = degs[v]
            if d == 1:
                # Degree-1: some optimum takes the neighbour.
                mask, new_low = _remove(adj, mask, degs, adj[v] & mask)
                cost += 1
                low.extend(new_low)
            elif d == 2:
                nb = adj[v] & mask
                a = (nb & -nb).bit_length() - 1
                rest = nb & (nb - 1)
                b = (rest & -rest).bit_length() - 1
                if (adj[a] >> b) & 1:
                    # Degree-2 triangle: some optimum takes both
                    # neighbours a and b.
                    mask, new_low = _remove(adj, mask, degs, nb)
                    cost += 2
                    low.extend(new_low)
                else:
                    # Degree-2 folding: fold v, a, b into a single
                    # vertex (reusing v's bit) adjacent to the union
                    # of a's and b's neighbourhoods.  The cover size
                    # of the original is one more than the folded
                    # graph's.  Adjacency changes, so memoisation is
                    # disabled in folded subtrees.
                    new_mask = mask & ~((1 << a) | (1 << b))
                    neighbours = ((adj[a] | adj[b]) & new_mask) & ~(1 << v)
                    new_adj = list(adj)
                    new_adj[v] = neighbours
                    new_adj[a] = 0
                    new_adj[b] = 0
                    degs[a] = 0
                    degs[b] = 0
                    degs[v] = neighbours.bit_count()
                    wbits = neighbours
                    while wbits:
                        lsb = wbits & -wbits
                        w = lsb.bit_length() - 1
                        wbits ^= lsb
                        new_adj[w] = (adj[w] & ~((1 << a) | (1 << b))) | (1 << v)
                        degs[w] = (new_adj[w] & new_mask).bit_count()
                        if degs[w] <= 2:
                            low.append(w)
                    adj = new_adj
                    folded = True
                    cost += 1
                    if degs[v] == 0:
                        mask = new_mask & ~(1 << v)
                    else:
                        mask = new_mask
                        if degs[v] <= 2:
                            low.append(v)
        if not mask:
            return cost
        if budget is None:
            budget = cost + _greedy_upper_bound(adj, mask, degs,
                                                _vertices(mask))
            budget_box[0] = budget
        if cost >= budget:
            return cost
        bound = budget - cost
        if not folded:
            got = exact.get(mask)
            if got is not None:
                return cost + got
            if lower.get(mask, 0) >= bound:
                return budget

        pc = mask.bit_count()
        edge_twice = sum(degs)
        if edge_twice < 2 * (pc - 1):
            # Certainly disconnected: solve the pieces separately.
            comp = _component_of(adj, mask)
            if comp != mask:
                other = mask & ~comp
                lb_other = _matching_lb(adj, other)
                d1 = bytearray(degs)
                for w in _vertices(other):
                    d1[w] = 0
                low1 = [w for w in _vertices(comp) if 1 <= d1[w] <= 2]
                r1 = search(adj, comp, d1, bound - lb_other, low1, folded)
                if r1 >= bound - lb_other:
                    return budget
                d2 = bytearray(degs)
                for w in _vertices(comp):
                    d2[w] = 0
                low2 = [w for w in _vertices(other) if 1 <= d2[w] <= 2]
                r2 = search(adj, other, d2, bound - r1, low2, folded)
                if r2 >= bound - r1:
                    return budget
                if not folded:
                    exact[mask] = r1 + r2
                return cost + r1 + r2

        dmax = max(degs)
        # Cheap lower bound: each cover vertex covers <= dmax edges.
        lb = (edge_twice // 2 + dmax - 1) // dmax
        if lb >= bound:
            if not folded and lb > lower.get(mask, 0):
                lower[mask] = lb
            return budget
        if bound - lb <= 2:
            # Close to the budget: the stronger maximal-matching
            # lower bound is worth computing.
            mlb = _matching_lb(adj, mask)
            if mlb > lb:
                lb = mlb
            if lb >= bound:
                if not folded and lb > lower.get(mask, 0):
                    lower[mask] = lb
                return budget

        # --- bounded search: branch on a maximum-degree vertex ---
        v = degs.index(dmax)
        nb = adj[v] & mask
        best = bound
        if dmax >= 4:
            branches = ((1, 1 << v), (dmax, (1 << v) | nb))
        else:
            branches = ((dmax, (1 << v) | nb), (1, 1 << v))
        for cst, removed in branches:
            if cst >= best:
                continue
            d1 = bytearray(degs)
            m1, low1 = _remove(adj, mask, d1, removed)
            r = cst + search(adj, m1, d1, best - cst, low1, folded)
            if r < best:
                best = r
            if best <= lb:
                break
        if best < bound:
            if not folded:
                exact[mask] = best
            return cost + best
        if not folded and bound > lower.get(mask, 0):
            lower[mask] = bound
        return budget

    low = [v for v in vertices if 1 <= degs[v] <= 2]
    result = search(adj, mask, degs, None, low, False)
    upper = budget_box[0]
    if upper is not None and result >= upper:
        return upper
    return result


# ----------------------------------------------------------------------
# Denser components: maximum clique in the complement (BBMC)
# ----------------------------------------------------------------------

def _complement_clique_cover(adj, mask, degs, vertices):
    """Cover size via maximum independent set = clique in complement."""
    pc = len(vertices)
    # Relabel by increasing original degree (decreasing complement
    # degree) so greedy colouring meets promising vertices first.
    order = sorted(vertices, key=degs.__getitem__)
    pos = [0] * len(adj)
    for k, v in enumerate(order):
        pos[v] = k
    full = (1 << pc) - 1
    cadj = [0] * pc
    edges = sum(degs[v] for v in vertices) // 2
    if edges * 2 <= pc * (pc - 1) // 2:
        # Original graph is the sparser side: remap it, then complement.
        for k, v in enumerate(order):
            nb = adj[v] & mask
            m = 0
            while nb:
                lsb = nb & -nb
                m |= 1 << pos[lsb.bit_length() - 1]
                nb ^= lsb
            cadj[k] = full & ~m & ~(1 << k)
    else:
        # Complement is sparser: remap it directly.
        for k, v in enumerate(order):
            nb = mask & ~adj[v] & ~(1 << v)
            m = 0
            while nb:
                lsb = nb & -nb
                m |= 1 << pos[lsb.bit_length() - 1]
                nb ^= lsb
            cadj[k] = m

    # Lower bound on the clique size: greedy clique in the complement
    # (equivalently a greedy independent set in the original graph).
    cand = full
    best = 0
    while cand:
        v = (cand & -cand).bit_length() - 1
        best += 1
        cand &= cadj[v]
    best_box = [best]

    def expand(depth, cand):
        # Greedy colouring of the complement graph: colour classes are
        # cliques of the original graph, so depth + colour bounds any
        # clique reachable from here.
        verts = []
        colours = []
        vappend = verts.append
        cappend = colours.append
        uncoloured = cand
        colour = 0
        while uncoloured:
            colour += 1
            avail = uncoloured
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                vappend(v)
                cappend(colour)
                uncoloured &= ~lsb
                avail &= ~lsb
                avail &= ~cadj[v]
        for idx in range(len(verts) - 1, -1, -1):
            if depth + colours[idx] <= best_box[0]:
                return
            v = verts[idx]
            new_cand = cand & cadj[v]
            if new_cand:
                expand(depth + 1, new_cand)
            elif depth + 1 > best_box[0]:
                best_box[0] = depth + 1
            cand &= ~(1 << v)

    expand(0, full)
    return pc - best_box[0]


# ----------------------------------------------------------------------
# Whole graph
# ----------------------------------------------------------------------

def solve_graph(n, adj):
    """Exact minimum vertex cover size for adjacency bitmasks ``adj``."""
    if n <= 0:
        return 0
    mask = 0
    for i in range(n):
        if adj[i]:
            mask |= 1 << i
    total = 0
    while mask:
        comp, side0, side1 = _component_and_sides(adj, mask)
        mask &= ~comp
        vertices = _vertices(comp)
        pc = len(vertices)
        if pc == 1:
            continue  # isolated vertex (already stripped, be safe)
        degs = bytearray(len(adj))
        edge_twice = 0
        for v in vertices:
            d = (adj[v] & comp).bit_count()
            degs[v] = d
            edge_twice += d
        if side0 is not None:
            total += _bipartite_cover(adj, side0, side1, len(adj))
        elif edge_twice >= _BBMC_MIN_AVG_DEG * pc:
            total += _complement_clique_cover(adj, comp, degs, vertices)
        else:
            total += _kernel_cover(adj, comp, degs, vertices, n)
    return total


def main():
    names = [name for name in os.listdir("/input") if name.endswith(".in")]
    if not names:
        return
    name = sorted(names)[0]
    with open(os.path.join("/input", name), "rb") as fh:
        ints = list(map(int, fh.read().split()))
    answers = []
    if ints:
        t = ints[0]
        idx = 1
        bits = _BITS
        for _ in range(t):
            if idx + 1 >= len(ints):
                break
            n = ints[idx]
            m = ints[idx + 1]
            idx += 2
            adj = [0] * n
            for _ in range(m):
                u = ints[idx]
                v = ints[idx + 1]
                idx += 2
                if u != v:
                    adj[u] |= bits[v]
                    adj[v] |= bits[u]
            answers.append(solve_graph(n, adj))
    os.makedirs("/output", exist_ok=True)
    out_name = name[:-3] + ".out"
    with open(os.path.join("/output", out_name), "w") as fh:
        fh.write("\n".join(map(str, answers)))
        if answers:
            fh.write("\n")


if __name__ == "__main__":
    main()

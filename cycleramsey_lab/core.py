"""Exact small-scale laboratory for the cycle--clique Ramsey theorem.

R(C_m, K_n) is the least N such that every graph on N vertices contains
a cycle of length m or an independent set of size n (a K_n in the
complement).  Chen--Zhang--Zhang (arXiv:2612.30807v1) prove the
Erdos--Faudree--Rousseau--Schelp conjecture R(C_m, K_n) = (m-1)(n-1)+1
for m >= n >= 3, with the sole exception R(C_3, K_3) = 6.

Everything here is exact: graphs are adjacency bitmasks, counts are
integers, ratios are Fractions.  The only float use is seeded Monte
Carlo diagnostics, always labelled as such.

Conventions: a graph is a tuple of N ints; bit j of adj[i] is set iff
{i, j} is an edge.  "Red" = the graph G (must avoid C_m), "blue" = the
complement (must avoid K_n, i.e. alpha(G) < n).  An *avoiding* graph on
N vertices for (m, n) has no C_m and alpha(G) <= n-1.
"""
from fractions import Fraction
from itertools import combinations, permutations
import random

__all__ = [
    "ramsey_formula", "extremal_graph", "graph_from_edges", "edge_count",
    "degrees", "complement", "has_cycle", "cycle_lengths", "alpha",
    "omega", "is_clique", "is_independent", "creates_cycle",
    "creates_clique", "count_avoiding", "count_avoiding_by_degree",
    "avoiding_graphs", "avoiding_representatives",
    "canonical_form", "isomorphism_types", "degree_sequence",
    "edit_distance_to_extremal", "partitions_into_blocks",
    "lemma22_check", "lemma31_shorten", "layer_recurrence_slack",
    "pair_counting", "perturbations", "random_avoidance_mc",
    "all_graphs",
]


# ---------------------------------------------------------------- basics

def ramsey_formula(m, n):
    """(m-1)(n-1)+1, with the (3,3) exception R = 6 (Theorem 1.1)."""
    if (m, n) == (3, 3):
        return 6
    return (m - 1) * (n - 1) + 1


def graph_from_edges(N, edges):
    adj = [0] * N
    for u, v in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    return tuple(adj)


def extremal_graph(m, n):
    """Chvatal--Harary extremal example: n-1 disjoint copies of K_{m-1}.

    Order (m-1)(n-1) = R-1, no C_m (each component has m-1 vertices),
    alpha = n-1 (at most one vertex per copy).  Vertices are blocked
    consecutively: block b is {(b*(m-1)) .. (b*(m-1)+m-2)}.
    """
    blocks = []
    for b in range(n - 1):
        blocks.append(tuple(range(b * (m - 1), (b + 1) * (m - 1))))
    N = (m - 1) * (n - 1)
    edges = []
    for blk in blocks:
        edges.extend(combinations(blk, 2))
    return graph_from_edges(N, edges)


def edge_count(adj):
    return sum(bin(a).count("1") for a in adj) // 2


def degrees(adj):
    return tuple(bin(a).count("1") for a in adj)


def degree_sequence(adj):
    return tuple(sorted(degrees(adj), reverse=True))


def complement(adj):
    N = len(adj)
    full = (1 << N) - 1
    return tuple(full & ~adj[i] & ~(1 << i) for i in range(N))


def is_clique(adj, verts):
    return all((adj[u] >> v) & 1 for u, v in combinations(verts, 2))


def is_independent(adj, verts):
    return all(not (adj[u] >> v) & 1 for u, v in combinations(verts, 2))


def _bits(mask):
    out = []
    while mask:
        b = mask & -mask
        out.append(b.bit_length() - 1)
        mask ^= b
    return out


def omega(adj):
    """Clique number by Tomita-style branch and bound with greedy
    colouring bounds (exact; fast well beyond subset enumeration)."""
    N = len(adj)
    best = 0

    def colour_sort(verts):
        # greedy colouring: returns (order, colour numbers)
        order, colours = [], []
        uncoloured = list(verts)
        colour = 0
        while uncoloured:
            colour += 1
            avail = list(uncoloured)
            while avail:
                v = avail.pop()
                order.append(v)
                colours.append(colour)
                uncoloured.remove(v)
                avail = [w for w in avail if not (adj[v] >> w) & 1]
        return order, colours

    def expand(depth, verts):
        nonlocal best
        order, colours = colour_sort(verts)
        for i in range(len(order) - 1, -1, -1):
            if depth + colours[i] <= best:
                return
            v = order[i]
            new_verts = [w for w in order[:i] if (adj[v] >> w) & 1]
            if new_verts:
                expand(depth + 1, new_verts)
            elif depth + 1 > best:
                best = depth + 1

    expand(0, list(range(N)))
    return best


def alpha(adj):
    """Independence number: omega of the complement."""
    return omega(complement(adj))


def has_cycle(adj, m):
    """True iff adj contains a (not necessarily induced) cycle C_m."""
    N = len(adj)
    if m > N:
        return False
    for start in range(N):
        # DFS simple paths of m-1 edges from start, vertices > start
        # except the closing vertex, to cut symmetry.
        stack = [(start, 1 << start, 0)]
        while stack:
            x, seen, depth = stack.pop()
            if depth == m - 1:
                if (adj[x] >> start) & 1:
                    return True
                continue
            for y in _bits(adj[x] & ~seen):
                if y < start:
                    continue
                stack.append((y, seen | (1 << y), depth + 1))
    return False


def cycle_lengths(adj):
    """Sorted tuple of cycle lengths present (3..N)."""
    return tuple(m for m in range(3, len(adj) + 1) if has_cycle(adj, m))


def all_graphs(N):
    """Yield every labeled graph on N vertices as adjacency tuples."""
    edges = [(i, j) for i in range(N) for j in range(i + 1, N)]
    for mask in range(1 << len(edges)):
        adj = [0] * N
        for idx, (u, v) in enumerate(edges):
            if (mask >> idx) & 1:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
        yield tuple(adj)


# ------------------------------------------------- incremental pruning
# Adding edge {u, v} (currently absent) to `adj` creates a C_m iff adj
# already has a u--v path of length m-1; it creates a K_n iff the common
# neighbourhood of u, v already contains a K_{n-2}.  Specialised bitset
# checks for the small m, n used here, generic DFS fallback otherwise.

def _union_nbr(adj, mask):
    s = 0
    while mask:
        b = mask & -mask
        s |= adj[b.bit_length() - 1]
        mask ^= b
    return s


def creates_cycle(adj, u, v, m):
    if m == 3:
        return (adj[u] & adj[v]) != 0
    if m == 4:
        # u-x-y-v: y in N(v) adjacent to some x in N(u)
        return (_union_nbr(adj, adj[u]) & adj[v]) != 0
    if m == 5:
        # u-x-y-z-v: middle vertex y adjacent to N(u) and to N(v),
        # with distinct attachment vertices x != z.
        A = _union_nbr(adj, adj[u])
        B = _union_nbr(adj, adj[v])
        cand = A & B & ~((1 << u) | (1 << v))
        for y in _bits(cand):
            xs = adj[u] & adj[y]
            zs = adj[v] & adj[y]
            if xs and zs and not (xs == zs and xs & (xs - 1) == 0):
                return True
        return False
    if m == 6:
        # u-x-y-z-w-v: middle edge y-z, x in N(u) cap N(y),
        # w in N(v) cap N(z), all six vertices distinct.  (y may well
        # be adjacent to u and z to v; only distinctness matters.)
        N = len(adj)
        for y in range(N):
            if y in (u, v):
                continue
            xs = adj[u] & adj[y]
            if not xs:
                continue
            for z in _bits(adj[y]):
                if z in (u, v, y):
                    continue
                ws = adj[v] & adj[z]
                if not ws:
                    continue
                for x in _bits(xs):
                    if x == z:
                        continue
                    for w in _bits(ws):
                        if w != y and w != x:
                            return True
        return False
    # generic: simple path of length m-1 from u to v
    stack = [(u, 1 << u, 0)]
    while stack:
        x, seen, depth = stack.pop()
        if depth == m - 1:
            if x == v:
                return True
            continue
        if x == v:
            continue
        for y in _bits(adj[x] & ~seen):
            stack.append((y, seen | (1 << y), depth + 1))
    return False


def creates_clique(adj, u, v, n):
    common = adj[u] & adj[v]
    if n == 2:
        return True
    if n == 3:
        return common != 0
    if n == 4:
        for x in _bits(common):
            if adj[x] & common:
                return True
        return False
    verts = _bits(common)
    for sub in combinations(verts, n - 2):
        if is_clique(adj, sub):
            return True
    return False


# ------------------------------------------------------- exact counting

def _backtrack(N, m, n, collect):
    edges = [(i, j) for i in range(N) for j in range(i + 1, N)]
    red = [0] * N
    blue = [0] * N
    count = 0
    nodes = 0
    graphs = []

    def rec(idx):
        nonlocal count, nodes
        nodes += 1
        if idx == len(edges):
            count += 1
            if collect:
                graphs.append(tuple(red))
            return
        u, v = edges[idx]
        if not creates_cycle(red, u, v, m):
            red[u] |= 1 << v
            red[v] |= 1 << u
            rec(idx + 1)
            red[u] &= ~(1 << v)
            red[v] &= ~(1 << u)
        if not creates_clique(blue, u, v, n):
            blue[u] |= 1 << v
            blue[v] |= 1 << u
            rec(idx + 1)
            blue[u] &= ~(1 << v)
            blue[v] &= ~(1 << u)

    rec(0)
    return count, nodes, graphs


def count_avoiding(N, m, n):
    """(number of labeled avoiding graphs on N vertices, search nodes).

    Edge-by-edge 2-colouring backtracking: red edge forbidden if it
    closes a C_m, blue edge forbidden if it closes a K_n in the
    complement.  Count 0 at N = R(C_m, K_n) certifies the upper bound
    for that pair; count > 0 at N = R-1 certifies sharpness.
    """
    count, nodes, _ = _backtrack(N, m, n, collect=False)
    return count, nodes


def count_avoiding_by_degree(N, m, n):
    """Exact avoiding count with symmetry breaking on vertex 0.

    For each d, fix N(0) = {1..d} (red) and the rest blue, backtrack
    the remaining edges, and multiply by C(N-1, d).  Returns
    (total, nodes, per_degree) where per_degree[d] is the number of
    labeled avoiding graphs in which vertex 0 has red degree d --
    by symmetry also the degree distribution of a uniform vertex in
    a uniform avoiding graph, as exact counts.
    """
    from math import comb
    total = 0
    nodes = 0
    per_degree = {}
    edges = [(i, j) for i in range(1, N) for j in range(i + 1, N)]
    for d in range(N):
        red = [0] * N
        blue = [0] * N
        ok = True
        for v in range(1, N):
            if v <= d:
                if creates_cycle(red, 0, v, m):
                    ok = False
                    break
                red[0] |= 1 << v
                red[v] |= 1 << 0
            else:
                if creates_clique(blue, 0, v, n):
                    ok = False
                    break
                blue[0] |= 1 << v
                blue[v] |= 1 << 0
        cnt = 0
        if ok:
            def rec(idx):
                nonlocal cnt, nodes
                nodes += 1
                if idx == len(edges):
                    cnt += 1
                    return
                u, v = edges[idx]
                if not creates_cycle(red, u, v, m):
                    red[u] |= 1 << v
                    red[v] |= 1 << u
                    rec(idx + 1)
                    red[u] &= ~(1 << v)
                    red[v] &= ~(1 << u)
                if not creates_clique(blue, u, v, n):
                    blue[u] |= 1 << v
                    blue[v] |= 1 << u
                    rec(idx + 1)
                    blue[u] &= ~(1 << v)
                    blue[v] &= ~(1 << u)

            rec(0)
        per_degree[d] = comb(N - 1, d) * cnt
        total += per_degree[d]
    return total, nodes, per_degree


def avoiding_representatives(N, m, n):
    """Avoiding graphs with N(0) = {1..d} fixed, each with weight
    C(N-1, d): every labeled avoiding graph is represented exactly
    once up to relabeling of {1..N-1} fixing the neighbour set of 0,
    so isomorphism-invariant statistics weighted by these weights
    give exact labeled counts."""
    from math import comb
    out = []
    edges = [(i, j) for i in range(1, N) for j in range(i + 1, N)]
    for d in range(N):
        red = [0] * N
        blue = [0] * N
        ok = True
        for v in range(1, N):
            if v <= d:
                if creates_cycle(red, 0, v, m):
                    ok = False
                    break
                red[0] |= 1 << v
                red[v] |= 1 << 0
            else:
                if creates_clique(blue, 0, v, n):
                    ok = False
                    break
                blue[0] |= 1 << v
                blue[v] |= 1 << 0
        if not ok:
            continue

        def rec(idx):
            if idx == len(edges):
                out.append((tuple(red), comb(N - 1, d)))
                return
            u, v = edges[idx]
            if not creates_cycle(red, u, v, m):
                red[u] |= 1 << v
                red[v] |= 1 << u
                rec(idx + 1)
                red[u] &= ~(1 << v)
                red[v] &= ~(1 << u)
            if not creates_clique(blue, u, v, n):
                blue[u] |= 1 << v
                blue[v] |= 1 << u
                rec(idx + 1)
                blue[u] &= ~(1 << v)
                blue[v] &= ~(1 << u)

        rec(0)
    return out


def avoiding_graphs(N, m, n):
    """List of all labeled avoiding graphs (red adjacency tuples)."""
    _, _, graphs = _backtrack(N, m, n, collect=True)
    return graphs


# ------------------------------------------------- isomorphism / shape

def canonical_form(adj):
    """Least edge-bitmask over all relabelings (small N only)."""
    N = len(adj)
    edges = [(i, j) for i in range(N) for j in range(i + 1, N)]
    best = None
    for perm in permutations(range(N)):
        mask = 0
        for idx, (i, j) in enumerate(edges):
            if (adj[perm[i]] >> perm[j]) & 1:
                mask |= 1 << idx
        if best is None or mask < best:
            best = mask
    return best


def isomorphism_types(graphs):
    """Dict canonical_form -> number of labeled graphs of that type."""
    types = {}
    for g in graphs:
        c = canonical_form(g)
        types[c] = types.get(c, 0) + 1
    return types


def partitions_into_blocks(N, block_size):
    """Set partitions of {0..N-1} into blocks of exactly block_size,
    each as a frozenset of frozensets (the extremal labelings)."""
    if N % block_size:
        return []
    out = []

    def rec(remaining, blocks):
        if not remaining:
            out.append(frozenset(blocks))
            return
        first = min(remaining)
        rest = sorted(remaining - {first})
        for others in combinations(rest, block_size - 1):
            blk = frozenset((first,) + others)
            rec(remaining - blk, blocks + [blk])

    rec(frozenset(range(N)), [])
    return out


_EXTREMAL_MASKS = {}


def _extremal_masks(N, block_size):
    key = (N, block_size)
    if key not in _EXTREMAL_MASKS:
        edges = [(i, j) for i in range(N) for j in range(i + 1, N)]
        pos = {e: idx for idx, e in enumerate(edges)}
        masks = []
        for blocks in partitions_into_blocks(N, block_size):
            mask = 0
            for blk in blocks:
                for e in combinations(sorted(blk), 2):
                    mask |= 1 << pos[e]
            masks.append(mask)
        _EXTREMAL_MASKS[key] = (edges, masks)
    return _EXTREMAL_MASKS[key]


def edit_distance_to_extremal(adj, m, n):
    """Min symmetric-difference edge distance to any labeling of the
    extremal graph (n-1 disjoint K_{m-1}) on the same vertex set."""
    N = len(adj)
    edges, masks = _extremal_masks(N, m - 1)
    mask = 0
    for idx, (i, j) in enumerate(edges):
        if (adj[i] >> j) & 1:
            mask |= 1 << idx
    return min(bin(mask ^ t).count("1") for t in masks)


def perturbations(m, n):
    """One-edge perturbations of the extremal graph, classified exactly.

    Returns dict with, for adding one cross-block edge and for deleting
    one in-block edge: whether C_m appears, the new alpha, and whether
    the result still avoids (no C_m and alpha <= n-1).  By symmetry one
    representative of each kind suffices when n >= 3, m >= 4.
    """
    adj = extremal_graph(m, n)
    N = len(adj)
    out = {}
    # add cross edge {0, m-1} (first vertex of block 0, first of block 1)
    u, v = 0, m - 1
    added = list(adj)
    added[u] |= 1 << v
    added[v] |= 1 << u
    added = tuple(added)
    out["add_cross"] = {
        "has_Cm": has_cycle(added, m),
        "alpha": alpha(added),
        "avoids": (not has_cycle(added, m)) and alpha(added) <= n - 1,
        "cycle_lengths": cycle_lengths(added),
    }
    # delete in-block edge {0, 1}
    removed = list(adj)
    removed[0] &= ~(1 << 1)
    removed[1] &= ~(1 << 0)
    removed = tuple(removed)
    out["delete_in"] = {
        "has_Cm": has_cycle(removed, m),
        "alpha": alpha(removed),
        "avoids": (not has_cycle(removed, m)) and alpha(removed) <= n - 1,
        "cycle_lengths": cycle_lengths(removed),
    }
    return out


# ------------------------------------------------------- lemma analogues

def lemma22_check(adj, c):
    """Verify Lemma 2.2's conclusion constructively on one graph.

    c is a positive Fraction.  If |F| <= c*alpha(F) returns None
    (hypothesis fails).  Otherwise chooses an induced subgraph H of
    minimum order with |H| > c*alpha(H) and checks: H connected, and
    |N_H[I]| > c|I| for every nonempty independent set I of H.
    Returns (H_vertices, ok, worst_slack) with worst_slack the minimum
    of |N_H[I]| - c|I| over nonempty independent I (a Fraction).
    """
    N = len(adj)
    if Fraction(N) <= c * alpha(adj):
        return None
    best = None
    for size in range(1, N + 1):
        for sub in combinations(range(N), size):
            sub_adj = _induced(adj, sub)
            if Fraction(size) > c * alpha(sub_adj):
                best = sub
                break
        if best is not None:
            break
    H = best
    h_adj = _induced(adj, H)
    # connectivity
    seen = {0}
    stack = [0]
    while stack:
        x = stack.pop()
        for y in _bits(h_adj[x]):
            if y not in seen:
                seen.add(y)
                stack.append(y)
    connected = len(seen) == len(H)
    worst = None
    ok = connected
    for size in range(1, len(H) + 1):
        for sub in combinations(range(len(H)), size):
            if not is_independent(h_adj, sub):
                continue
            closed = set(sub)
            for x in sub:
                closed.update(_bits(h_adj[x]))
            slack = Fraction(len(closed)) - c * size
            if worst is None or slack < worst:
                worst = slack
            if slack <= 0:
                ok = False
    return H, ok, worst


def _induced(adj, verts):
    pos = {v: i for i, v in enumerate(verts)}
    out = []
    for v in verts:
        mask = 0
        for w in _bits(adj[v]):
            if w in pos:
                mask |= 1 << pos[w]
        out.append(mask)
    return tuple(out)


def lemma31_shorten(k, t, components):
    """Simulate Lemma 3.1's shortening on an abstract cycle.

    A cycle D of length k+sigma (1 <= sigma < t) contains a clique Q
    of t vertices; `components` lists the sizes of the components of
    D-Q in cyclic order (sum = k+sigma-t).  Repeatedly bypass a
    smallest component (join its two Q-neighbours directly) while the
    length exceeds k.  Returns (final_length, steps, smallest_first)
    where smallest_first is the smallest component size at the start;
    the lemma claims smallest <= sigma at every stage and that the
    process reaches length exactly k retaining all of Q.
    """
    comps = list(components)
    length = t + sum(comps)
    sigma = length - k
    smallest_first = min(comps) if comps else 0
    steps = 0
    while length > k:
        if not comps:
            break
        s = min(comps)
        comps.remove(s)
        length -= s
        steps += 1
    return length, steps, smallest_first, sigma


def layer_recurrence_slack(k, p_prev):
    """Lemma 2.5 layer step: from kp_{i-1}+1 <= 4 + (k/2)(p_{i-1}+p_i-3)
    one gets p_i >= p_{i-1} + 3 - 6/k.  Returns the exact Fraction
    lower bound minus (p_prev+2): positive iff integrality forces
    p_i >= p_prev+3.  (k >= 8 in the proof.)"""
    bound = Fraction(p_prev) + 3 - Fraction(6, k)
    return bound - (p_prev + 2)


def pair_counting(k, t):
    """Final counting of Section 4, as exact integer checks.

    Returns dict: 2t >= k+1 (pairs at every x), t + (k-t+1) = k+1
    (singleton case), and 5 <= t <= k <= 2t-1 feasibility (3.1)."""
    return {
        "two_t_ge_k_plus_1": 2 * t >= k + 1,
        "singleton_total": t + (k - t + 1),
        "feasible_31": 5 <= t <= k <= 2 * t - 1,
    }


# ------------------------------------------------------------- Monte Carlo

def random_avoidance_mc(N, m, n, p, trials, seed):
    """Seeded Monte Carlo (floats): fraction of G(N, p) graphs that
    avoid (no C_m and alpha < n), contain C_m, or have alpha >= n."""
    rng = random.Random(seed)
    edges = [(i, j) for i in range(N) for j in range(i + 1, N)]
    avoid = has_cm = big_alpha = 0
    for _ in range(trials):
        adj = [0] * N
        for u, v in edges:
            if rng.random() < p:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
        adj = tuple(adj)
        cm = has_cycle(adj, m)
        ba = alpha(adj) >= n
        has_cm += cm
        big_alpha += ba
        avoid += (not cm) and (not ba)
    return {
        "avoid": avoid / trials,
        "has_Cm": has_cm / trials,
        "alpha_ge_n": big_alpha / trials,
    }

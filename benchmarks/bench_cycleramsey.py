"""15 tables: exact cycle--clique Ramsey laboratory.

Certifies R(C_m, K_n) = (m-1)(n-1)+1 (exception R(C_3,K_3) = 6) by
exact backtracking for (m, n) in {(3,3), (4,3), (5,3), (6,3), (4,4)},
classifies the avoiding graphs at N = R-1, and checks the proof's
lemmas (2.2, 2.5 layer step, 3.1 shortening, 3.3, final pair
counting) at exact small scale.  Monte Carlo rows are seeded floats.
"""
import os
import sys
import time
from collections import Counter
from fractions import Fraction as F
from math import comb

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from cycleramsey_lab import core as g

T0 = time.time()


def wcounter(pairs, fn):
    c = Counter()
    for adj, w in pairs:
        c[fn(adj)] += w
    return c


print("== 1. Extremal construction (n-1 copies of K_{m-1}): lower bound ==")
print(f"{'(m,n)':>7} {'N=R-1':>6} {'edges':>6} {'alpha':>6} {'omega':>6} "
      f"{'deg':>4} {'has C_m':>8} cycle lengths")
for m in range(3, 9):
    for n in range(3, m + 1):
        adj = g.extremal_graph(m, n)
        print(f"{(m, n)!s:>7} {len(adj):>6} {g.edge_count(adj):>6} "
              f"{g.alpha(adj):>6} {g.omega(adj):>6} {g.degrees(adj)[0]:>4} "
              f"{g.has_cycle(adj, m)!s:>8} {g.cycle_lengths(adj)}")

print("\n== 2. Exact certification both sides (backtracking, sym. breaking) ==")
print(f"{'(m,n)':>7} {'R':>4} {'avoid(R-1)':>12} {'nodes':>10} "
      f"{'avoid(R)':>10} {'nodes':>10} {'avoid frac at R-1':>20}")
CERT = {}
for m, n in [(3, 3), (4, 3), (5, 3), (6, 3), (4, 4)]:
    R = g.ramsey_formula(m, n)
    c1, nd1, _ = g.count_avoiding_by_degree(R - 1, m, n)
    c2, nd2, _ = g.count_avoiding_by_degree(R, m, n)
    CERT[(m, n)] = (c1, c2)
    frac = F(c1, 2 ** comb(R - 1, 2))
    print(f"{(m, n)!s:>7} {R:>4} {c1:>12} {nd1:>10} {c2:>10} {nd2:>10} "
          f"{float(frac):>20.3e}")

print("\n== 3. Degree distribution of a uniform vertex, avoiding at R-1 ==")
for m, n in [(4, 3), (5, 3), (6, 3), (4, 4)]:
    R = g.ramsey_formula(m, n)
    total, _, per_deg = g.count_avoiding_by_degree(R - 1, m, n)
    dist = {d: F(c, total) for d, c in per_deg.items() if c}
    print(f"  {(m, n)} N={R-1}: " +
          ", ".join(f"deg {d}: {float(p):.4f}" for d, p in dist.items()) +
          f"   (extremal degree {m-2})")

print("\n== 4. n=3: avoiding graphs at R-1 are extremal or extremal+1 edge ==")
for m, n in [(4, 3), (5, 3), (6, 3)]:
    R = g.ramsey_formula(m, n)
    reps = g.avoiding_representatives(R - 1, m, n)
    dist = wcounter(reps, lambda a: g.edit_distance_to_extremal(a, m, n))
    print(f"  {(m, n)} N={R-1}: edit-distance distribution "
          f"{dict(sorted(dist.items()))}  (0 = extremal labelings)")

print("\n== 5. (4,4) at R-1=9: rich structure, edit distance up to 6 ==")
reps44 = g.avoiding_representatives(9, 4, 4)
dist = wcounter(reps44, lambda a: g.edit_distance_to_extremal(a, 4, 4))
print(f"  edit-distance distribution {dict(sorted(dist.items()))}")
print(f"  edges {dict(sorted(wcounter(reps44, g.edge_count).items()))}")
print(f"  delta {dict(wcounter(reps44, lambda a: min(g.degrees(a))).items())}"
      f"  Delta {dict(sorted(wcounter(reps44, lambda a: max(g.degrees(a))).items()))}")
print(f"  alpha {dict(wcounter(reps44, g.alpha).items())}"
      f"  omega {dict(wcounter(reps44, g.omega).items())}")
top = wcounter(reps44, g.degree_sequence).most_common(4)
print(f"  top degree sequences {top}")

print("\n== 6. Cycle-length sets among avoiding graphs at R-1 ==")
for m, n in [(5, 3), (6, 3), (4, 4)]:
    R = g.ramsey_formula(m, n)
    reps = reps44 if (m, n) == (4, 4) else g.avoiding_representatives(R - 1, m, n)
    cs = wcounter(reps, g.cycle_lengths)
    print(f"  {(m, n)}: " + ", ".join(f"{k}: {v}" for k, v in
                                       sorted(cs.items(), key=lambda kv: -kv[1])))

print("\n== 7. One-edge perturbations of the extremal graph (asymmetry) ==")
for m, n in [(4, 3), (5, 3), (6, 3), (4, 4), (5, 4), (6, 5)]:
    p = g.perturbations(m, n)
    print(f"  {(m, n)}: add cross edge -> avoids={p['add_cross']['avoids']} "
          f"alpha={p['add_cross']['alpha']};  delete in-block edge -> "
          f"avoids={p['delete_in']['avoids']} alpha={p['delete_in']['alpha']} "
          f"(=n) has_Cm={p['delete_in']['has_Cm']}")

print("\n== 8. Isomorphism types at R-1 (small cases, canonical forms) ==")
for N, m, n in [(5, 3, 3), (6, 4, 3)]:
    graphs = g.avoiding_graphs(N, m, n)
    types = g.isomorphism_types(graphs)
    print(f"  {(m, n)} N={N}: {len(graphs)} labeled, {len(types)} types, "
          f"sizes {sorted(types.values(), reverse=True)}")

print("\n== 9. Lemma 2.2 verified on all graphs N=5 + extremal examples ==")
for c in [F(3, 2), F(2), F(5, 2), F(3)]:
    tested = viol = 0
    worst = None
    for adj in g.all_graphs(5):
        r = g.lemma22_check(adj, c)
        if r is None:
            continue
        tested += 1
        viol += not r[1]
        worst = r[2] if worst is None or r[2] < worst else worst
    print(f"  c={c}: hypothesis holds for {tested}/1024 graphs, "
          f"violations {viol}, worst slack |N[I]|-c|I| = {worst}")

print("\n== 10. Lemma 2.5 layer step: p_i >= p_{i-1}+3 needs k>6 (proof k>=8) ==")
for k in range(5, 13):
    print(f"  k={k}: bound p_i-(p_{{i-1}}+2) >= {g.layer_recurrence_slack(k, 3)}"
          f"  integrality forces +3: {g.layer_recurrence_slack(k, 3) > 0}")

print("\n== 11. Lemma 3.1 shortening dichotomy over all compositions ==")
def comps(s, b):
    if b == 1:
        yield (s,)
        return
    for first in range(1, s - b + 2):
        for rest in comps(s - first, b - 1):
            yield (first,) + rest

tot = dich_bad = stage_ok = final_bad = 0
for k in range(8, 16):
    for t in range(5, k + 1):
        if k > 2 * t - 1:
            continue
        for sigma in range(1, t):
            S = k + sigma - t
            for b in range(1, min(t, S) + 1):
                for comp in comps(S, b):
                    tot += 1
                    if min(comp) > sigma and t - 2 * b < sigma - 1:
                        dich_bad += 1
                    c2, length, ok = list(comp), t + S, True
                    while length > k:
                        if not c2 or min(c2) > length - k:
                            ok = False
                            break
                        s = min(c2)
                        c2.remove(s)
                        length -= s
                    if ok:
                        stage_ok += 1
                        final_bad += length != k
print(f"  compositions {tot}, dichotomy violations {dich_bad}, "
      f"stage-condition holds {stage_ok}, final length != k: {final_bad}")

print("\n== 12. Lemma 3.3 + final pair counting arithmetic ==")
for t in range(5, 10):
    print(f"  t={t}: 3(t-2)={3*(t-2)} > 2(t-1)={2*(t-1)} "
          f"(d=2 and d=3 paths cannot coexist)")
bad = 0
for k in range(8, 31):
    for t in range(5, k + 1):
        if k <= 2 * t - 1:
            pc = g.pair_counting(k, t)
            bad += not (pc["two_t_ge_k_plus_1"]
                        and pc["singleton_total"] == k + 1)
print(f"  pair counting (2t>=k+1 and t+(k-t+1)=k+1) violations: {bad}")

print("\n== 13. Diagonal values and Lemma 2.1 reduction (m<=8 base cases) ==")
for m in range(3, 9):
    print(f"  R(C_{m},K_{m}) = {g.ramsey_formula(m, m)}"
          f"   (formula (m-1)^2+1 = {(m-1)**2+1})")

print("\n== 14. Search-node scaling: symmetry breaking vs plain backtracking ==")
for N, m, n in [(8, 5, 3), (9, 5, 3), (9, 4, 4)]:
    c1, nd1 = g.count_avoiding(N, m, n)
    c2, nd2, _ = g.count_avoiding_by_degree(N, m, n)
    print(f"  N={N} {(m, n)}: count {c1}={c2}, plain nodes {nd1}, "
          f"symmetry-broken nodes {nd2} ({nd1/max(nd2,1):.1f}x fewer)")

print("\n== 15. Monte Carlo G(N,p) avoidance (seeded, floats) ==")
for N, m, n, p in [(8, 5, 3, 0.3), (8, 5, 3, 0.5), (9, 5, 3, 0.4),
                   (9, 4, 4, 0.4), (10, 6, 3, 0.45)]:
    r = g.random_avoidance_mc(N, m, n, p, 4000, seed=7)
    print(f"  N={N} {(m, n)} p={p}: avoid {r['avoid']:.4f}, "
          f"has C_m {r['has_Cm']:.4f}, alpha>=n {r['alpha_ge_n']:.4f}")

print(f"\nTotal benchmark time: {time.time() - T0:.1f}s")

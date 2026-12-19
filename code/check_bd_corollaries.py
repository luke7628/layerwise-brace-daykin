"""Exact checks of the corollaries in "A Sharp Layerwise Brace-Daykin Theorem for Multiply Intersecting Families" (S. Han).
Usage: check_bd_corollaries.py out.json
1 threshold form:  r >= ceil(3s/2)-1  <=>  r+s <= floor((5r+2)/3)          (r, s <= 1500)
2 Erdos-Gallai switch: C(2d+1,2) <= C(d,2)+d(n-d)  <=>  n-d >= 3(d+1)/2     (d <= 1500, n <= 4000)
3 mu_p(BD_r) = sum_t B_t p^(n-t) (1-p)^t = p^r (r+1-rp)                       (Fractions, r,s <= 12)
4 top-layer lemma: a family of (d+1)-subsets of [n] with |F u F'| <= d+2 pairwise has size <= max(n-d, d+2);
  if n-d > d+2, size n-d forces a common d-set (sunflower)                     (brute force, max cliques)
5 uniform layers: for r <= k <= n-1 the k-layer of BD_r is non-trivial and r-wise intersecting   (small)
6 BD missing complex 1-skeleton = K_d join independent set (the Erdos-Gallai extremal graph)
"""
import sys, json, itertools, hashlib
from fractions import Fraction
from math import comb
import networkx as nx

out = {"script": "check_bd_corollaries.py", "checks": {}}
ok1 = all(((r >= -(-3 * s // 2) - 1) == (r + s <= (5 * r + 2) // 3)) for r in range(1, 1501) for s in range(1, 1501))
out["checks"]["1_threshold_form"] = ok1
ok2 = all(((comb(2 * d + 1, 2) <= comb(d, 2) + d * (n - d)) == (2 * (n - d) >= 3 * (d + 1)))
          for d in range(1, 1501) for n in range(2 * d + 1, 4001, 7))
out["checks"]["2_EG_switch"] = ok2
ok3 = True
for r in range(2, 13):
    for s in range(1, 13):
        n, d, b = r + s, s - 1, r + 1
        for p in (Fraction(1, 7), Fraction(1, 2), Fraction(5, 6)):
            q = 1 - p
            lhs = sum((comb(d, t) + b * (comb(d, t - 1) if t else 0)) * p ** (n - t) * q ** t for t in range(0, n + 1))
            if lhs != p ** r * (r + 1 - r * p):
                ok3 = False
out["checks"]["3_measure_formula"] = ok3
rows4 = []
ok4 = True
for d in range(1, 4):
    for n in range(d + 2, 10):
        S = [frozenset(c) for c in itertools.combinations(range(n), d + 1)]
        G = nx.Graph()
        G.add_nodes_from(range(len(S)))
        G.add_edges_from((i, j) for i, j in itertools.combinations(range(len(S)), 2) if len(S[i] | S[j]) <= d + 2)
        best, sunflower_forced = 0, True
        for cl in nx.find_cliques(G):
            best = max(best, len(cl))
            if n - d > d + 2 and len(cl) == n - d:
                core = frozenset.intersection(*[S[i] for i in cl])
                if len(core) != d:
                    sunflower_forced = False
        if best > max(n - d, d + 2) or best != max(n - d, d + 2) or not sunflower_forced:
            ok4 = False
        rows4.append({"d": d, "n": n, "max": best, "bound": max(n - d, d + 2), "sunflower_forced": sunflower_forced})
out["checks"]["4_top_layer"] = {"ok": ok4, "rows": rows4}
ok5 = True
for r in range(2, 7):
    for s in range(1, 5):
        n = r + s
        B = set(range(r + 1))
        for k in range(r, n):
            L = [set(c) for c in itertools.combinations(range(n), k) if len(B - set(c)) <= 1]
            if not L or set.intersection(*L):
                ok5 = False
            for tup in itertools.combinations_with_replacement(range(len(L)), r):
                if not set.intersection(*[L[i] for i in tup]):
                    ok5 = False
                    break
out["checks"]["5_uniform_layers_nontrivial_rwise"] = ok5
ok6 = True
for r in range(2, 9):
    for s in range(2, 7):
        n = r + s
        B = set(range(r + 1))
        D = set(range(r + 1, n))
        E = {frozenset(c) for c in itertools.combinations(range(n), 2) if len(set(c) & B) <= 1}
        EG = {frozenset((x, y)) for x, y in itertools.combinations(sorted(D), 2)} | {frozenset((x, y)) for x in D for y in B}
        if E != EG:
            ok6 = False
out["checks"]["6_BD_1_skeleton_is_EG_graph"] = ok6
out["all_ok"] = ok1 and ok2 and ok3 and ok4 and ok5 and ok6
out["script_sha256"] = hashlib.sha256(open(__file__, "rb").read()).hexdigest()
with open(sys.argv[1], "x", encoding="utf-8") as f:
    json.dump(out, f, indent=1)
print({k: (v if not isinstance(v, dict) else v["ok"]) for k, v in out["checks"].items()}, "all_ok", out["all_ok"])

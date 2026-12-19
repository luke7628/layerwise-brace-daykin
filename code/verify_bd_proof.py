"""Exact checks for "A Sharp Layerwise Brace-Daykin Theorem for Multiply Intersecting Families" (S. Han).

Written from the mathematics independently of check_bd.py.  Standard library only.
Numbers in brackets refer to the draft v0.1 of the paper: (3)/(5)/(6)/(7)/(8)/(9) below are the labels of an
earlier proof sketch; see README.md for the mapping to the lemmas of the paper.
Usage: verify_bd_proof.py out.json [D_enum=9] [D_formula=600] [seed=1]

Notation: d = s-1, b = r+1, target B_t = C(d,t) + b C(d,t-1) with b = ceil(3(d+1)/2).
A  Row-forcing lemma (draft Sec. 3).  For every candidate F of [2d+1], 2 <= |F| <= d (k = |F|-1 < d),
   with m = max F >= d+2, l = m-d-1: the l residue rows of [m] are disjoint, cover [m] and save d+1;
   "all rows lie in the principal shifted ideal <F>" must coincide with "criterion (3) fails" and with
   "the walk never reaches height l".  Survivor counts must equal formula (5), with c_j(l) computed by
   a first-passage DP (not by the cycle-lemma formula), and must not exceed B_t.
B  Principal-ideal saving (d <= 4): e(<F>) by set-cover DP; every row-forbidden F must have e(<F>) >= d+1;
   reports the sharper counts of t-sets F with e(<F>) <= d.
C  Cycle lemma: first-passage DP counts equal C((j+1)l, j)/(j+1) for j, l <= 14.
D  Exact integer sweep up to D_formula: direct sum E_k(d) (d <= 150) = recursion (7) form; final inequality
   for all 1 <= k < d; closed forms (6); D_k(k) = k-1; D_k(d) <= 0 for k >= 3, d >= k+1; inequality (8);
   ratio bound (9) with Fractions; top layer d+2 <= b; necessity at b = threshold-1.
E  Random complexes at n = b+d (d = 2, 3, 4): shifting to a stable complex keeps the f-vector and does not
   increase e; dichotomy "e(K-1) <= d-1 or every face of size >= 2 lies in [2d+1]"; f_t <= B_t.
"""
import sys, json, time, math, random, hashlib, platform, itertools
from fractions import Fraction
from math import comb

OUT = sys.argv[1]
D_ENUM = int(sys.argv[2]) if len(sys.argv) > 2 else 9
D_FORM = int(sys.argv[3]) if len(sys.argv) > 3 else 600
SEED = int(sys.argv[4]) if len(sys.argv) > 4 else 1
T0 = time.time()
res = {"script": "verify_bd_proof.py", "args": sys.argv[1:], "checks": {}}


def bthr(d):
    return -(-3 * (d + 1) // 2)


def target(d, t, b=None):
    b = bthr(d) if b is None else b
    return (comb(d, t) if t >= 0 else 0) + b * (comb(d, t - 1) if t >= 1 else 0)


# ---------- C: first-passage counts by DP ----------
_fp = {}


def first_passage(j, l):
    """words of length (j+1)l with j marks (step 1-l) and +1 otherwise; partial sums < l before the end, = l at the end"""
    if (j, l) in _fp:
        return _fp[(j, l)]
    L = (j + 1) * l
    # state: (marks used, height) after i steps, all heights so far < l (for i < L)
    cur = {(0, 0): 1}
    for i in range(L):
        nxt = {}
        for (u, h), c in cur.items():
            for mark in (0, 1):
                u2 = u + mark
                if u2 > j:
                    continue
                h2 = h + (1 - l if mark else 1)
                if i < L - 1 and h2 >= l:
                    continue
                nxt[(u2, h2)] = nxt.get((u2, h2), 0) + c
        cur = nxt
    val = cur.get((j, l), 0)
    _fp[(j, l)] = val
    return val


okC = True
for j in range(0, 15):
    for l in range(1, 15):
        if (j + 1) * l > 60:
            continue
        a = first_passage(j, l)
        q, rem = divmod(comb((j + 1) * l, j), j + 1)
        if rem != 0 or a != q:
            okC = False
res["checks"]["C_cycle_lemma_j<=14_l<=14_len<=60"] = okC


# ---------- A: row-forcing lemma and survivor counts ----------
def in_ideal(G, F_desc):
    """G in the principal shifted ideal of F: |G| <= |F| and G (decreasing) <= top |G| of F (decreasing)"""
    if len(G) > len(F_desc):
        return False
    return all(g <= f for g, f in zip(sorted(G, reverse=True), F_desc))


def criterion3(F, d, l):
    a = [0] + sorted(F)[:-1]  # a_0 = 0, a_1 < ... < a_k
    k = len(F) - 1
    return any(a[k - j] <= d - j * l for j in range(0, k + 1))


def walk_hits(F, d, l):
    m = max(F)
    S = set(F)
    h = 0
    for x in range(m - 1, 0, -1):  # positions below m in decreasing order
        h += (1 - l) if x in S else 1
        if h >= l:
            return True
    return False


def formula5(d, k):
    tot = comb(d + 1, k + 1)
    for j in range(0, k + 1):
        for l in range(1, d + 1):
            if j * l > d:
                break
            tot += first_passage(j, l) * comb(d - j * l, k - j)
    return tot


A = {"ok": True, "rows": [], "candidates": 0}
for d in range(1, D_ENUM + 1):
    N = 2 * d + 1
    for t in range(2, d + 1):
        k = t - 1
        surv = 0
        for F in itertools.combinations(range(1, N + 1), t):
            A["candidates"] += 1
            m = F[-1]
            if m <= d + 1:
                surv += 1
                continue
            l = m - d - 1
            rows = [list(range(m - i, 0, -l)) for i in range(l)]
            flat = sorted(x for r in rows for x in r)
            if flat != list(range(1, m + 1)) or sum(len(r) - 1 for r in rows) != d + 1:
                A["ok"] = False
            Fd = sorted(F, reverse=True)
            forced = all(in_ideal(r, Fd) for r in rows)
            c3 = criterion3(F, d, l)
            wk = walk_hits(F, d, l)
            if forced == c3 or c3 != wk:
                A["ok"] = False
            if not forced:
                surv += 1
        f5 = formula5(d, k)
        tg = target(d, t)
        if surv != f5 or surv > tg:
            A["ok"] = False
        A["rows"].append({"d": d, "s": d + 1, "t": t, "survivors": surv, "formula5": f5, "B_t": tg})
res["checks"]["A_row_forcing"] = A


# ---------- B: exact saving of principal shifted ideals, d <= 4 ----------
def max_saving(faces_masks, N):
    """faces_masks: list of bitmasks of faces (size >= 2), closed under subsets among size >= 2."""
    by_low = [[] for _ in range(N)]
    for M in faces_masks:
        low = (M & -M).bit_length() - 1
        by_low[low].append((M, bin(M).count("1") - 1))
    dp = [0] * (1 << N)
    for mask in range(1, 1 << N):
        low = (mask & -mask).bit_length() - 1
        best = dp[mask & (mask - 1)]
        for M, sv in by_low[low]:
            if M & mask == M:
                v = sv + dp[mask & ~M]
                if v > best:
                    best = v
        dp[mask] = best
    return dp[(1 << N) - 1]


B = {"ok": True, "rows": []}
for d in range(1, 5):
    N = 2 * d + 1
    for t in range(2, d + 2):
        sharp = 0
        for F in itertools.combinations(range(1, N + 1), t):
            Fd = sorted(F, reverse=True)
            faces = []
            for g in range(2, t + 1):
                for G in itertools.combinations(range(1, N + 1), g):
                    if in_ideal(G, Fd):
                        faces.append(sum(1 << (x - 1) for x in G))
            e = max_saving(faces, N)
            if e <= d:
                sharp += 1
            m = F[-1]
            if t <= d and m >= d + 2:
                l = m - d - 1
                rows = [list(range(m - i, 0, -l)) for i in range(l)]
                if all(in_ideal(r, Fd) for r in rows) and e < d + 1:
                    B["ok"] = False
        B["rows"].append({"d": d, "t": t, "sets_with_principal_saving_le_d": sharp, "B_t": target(d, t)})
res["checks"]["B_principal_ideals_d<=4"] = B


# ---------- D: exact sweep ----------
def c_cyc(j, l):
    return comb((j + 1) * l, j) // (j + 1)


def E_direct(d, k):
    return sum(c_cyc(j, l) * comb(d - j * l, k - j) for j in range(1, k + 1) for l in range(1, d // j + 1))


Dres = {"ok": True}
# E table by recursion: E[k][d] = sum_{v=k-1}^{d-1} E[k-1][v] + sum_{l<=d/k} c_k(l), with E[0][v] := 0
E = [[0] * (D_FORM + 1) for _ in range(D_FORM + 1)]
for k in range(1, D_FORM + 1):
    pref = 0  # running sum of E[k-1][v] for v from k-1
    csum = 0
    lmax = 0
    for d in range(k, D_FORM + 1):
        pref += E[k - 1][d - 1] if d - 1 >= k - 1 else 0
        while (lmax + 1) * k <= d:
            lmax += 1
            csum += c_cyc(k, lmax)
        E[k][d] = pref + csum
for d in range(1, 151):
    for k in range(1, d + 1):
        if E[k][d] != E_direct(d, k):
            Dres["ok"] = False
Dres["E_direct_equals_recursion_d<=150"] = Dres["ok"]
min_slack = None
for d in range(1, D_FORM + 1):
    b = bthr(d)
    for k in range(1, d):
        lhs = comb(d, k + 1) + (d + 1) * comb(d, k) + E[k][d]
        rhs = comb(d, k + 1) + b * comb(d, k)
        if lhs > rhs:
            Dres["ok"] = False
        sl = Fraction(rhs - lhs, comb(d, k))
        if min_slack is None or sl < min_slack[0]:
            min_slack = (sl, d, k)
    if d + 2 > b:
        Dres["ok"] = False
    # D_k(k) = k - 1
    if 2 * E[d][d] - (d + 1) * comb(d + 1, d + 1) != d - 1:
        Dres["ok"] = False
Dres["final_inequality_all_1<=k<d<=D_formula"] = Dres["ok"]
Dres["min_slack_over_C(d,k)"] = {"value": str(min_slack[0]), "d": min_slack[1], "k": min_slack[2]}
# closed forms (6)
ok6 = True
for d in range(2, D_FORM + 1):
    D2 = 2 * E[2][d] - 3 * comb(d + 1, 3)
    u = d // 2
    cf = Fraction(u * (-u * u + 3 * u + 1), 3) if d % 2 == 0 else Fraction(-u * (u + 1) * (u + 2), 3)
    if D2 != cf:
        ok6 = False
    if d >= 3 and (D2 > (comb(d, 2) if d % 2 == 0 else 0)):
        ok6 = False
Dres["closed_forms_6_and_allowance"] = ok6
# partial sums of D_2 from v = 2
ps, mx = 0, -10**9
for v in range(2, D_FORM + 1):
    ps += 2 * E[2][v] - 3 * comb(v + 1, 3)
    mx = max(mx, ps)
Dres["max_partial_sum_D2"] = mx
# D_k(d) <= 0 for k >= 3, d >= k+1 ; (8)
ok8 = True
okDk = True
for k in range(3, D_FORM):
    csum = 0
    for d in range(k + 1, D_FORM + 1):
        if 2 * E[k][d] - (k + 1) * comb(d + 1, k + 1) > 0:
            okDk = False
        csum = sum(c_cyc(k, l) for l in range(1, d // k + 1)) if d % k == 0 or d == k + 1 else csum
        if k - 2 + 2 * csum > comb(d + 1, k + 1):
            ok8 = False
Dres["Dk_le_0_k>=3"] = okDk
Dres["ineq_8"] = ok8
# (9)
ok9 = True
for k in range(3, 81):
    prev = None
    for m in range(2, 81):
        ratio = Fraction(2 * c_cyc(k, m), comb(k * m, k))
        if ratio > Fraction(7, 5) or ratio > 2 - Fraction(1, m):
            ok9 = False
        if prev is not None and ratio > prev:
            ok9 = False
        prev = ratio
    if Fraction(2 * c_cyc(k, 2), comb(2 * k, k)) != Fraction(4 * (2 * k + 1), (k + 1) * (k + 2)):
        ok9 = False
Dres["ratio_bound_9_k<=80_m<=80_and_monotone"] = ok9
# necessity: at b = threshold - 1, all pairs on 2d+1 points beat B_2
Dres["necessity_pairs"] = all(comb(2 * d + 1, 2) > comb(d, 2) + (bthr(d) - 1) * d for d in range(1, D_FORM + 1))
Dres["ok"] = Dres["ok"] and ok6 and okDk and ok8 and ok9 and Dres["necessity_pairs"] and mx <= 1
res["checks"]["D_exact_sweep"] = Dres


# ---------- E: random complexes ----------
def closure(sets):
    out = set()
    for S in sets:
        for g in range(1, len(S) + 1):
            for G in itertools.combinations(sorted(S), g):
                out.add(frozenset(G))
    return out


def e_of(faces, pts):
    pts = sorted(pts)
    idx = {p: i for i, p in enumerate(pts)}
    masks = [sum(1 << idx[x] for x in F) for F in faces if len(F) >= 2 and F <= set(pts)]
    return max_saving(masks, len(pts))


def shift_stable(faces):
    faces = set(faces)
    pts = sorted(set().union(*faces))
    changed = True
    while changed:
        changed = False
        for i, j in itertools.combinations(pts, 2):  # i < j
            new = set()
            for F in faces:
                if j in F and i not in F:
                    G = (F - {j}) | {i}
                    if G not in faces:
                        new.add((F, G))
            if new:
                for F, G in new:
                    faces.discard(F)
                    faces.add(G)
                changed = True
    return faces


def fvec(faces, n):
    f = [0] * (n + 1)
    for F in faces:
        f[len(F)] += 1
    f[0] = 1
    return f


rng = random.Random(SEED)
Eres = {"ok": True, "runs": []}
for d, count in ((2, 200), (3, 80), (4, 12)):
    b = bthr(d)
    n = b + d
    pts = list(range(1, n + 1))
    stats = {"d": d, "n": n, "complexes": 0, "deletion_branch": 0, "support_branch": 0, "max_f": [0] * (n + 1)}
    for _ in range(count):
        faces = closure([[p] for p in pts])
        fails = 0
        while fails < 25:
            g = rng.randint(2, d + 1)
            S = rng.sample(pts, g)
            cand = faces | closure([S])
            if cand == faces:
                fails += 1
                continue
            if e_of(cand, pts) <= d:
                faces = cand
                fails = 0
            else:
                fails += 1
        e0 = e_of(faces, pts)
        f0 = fvec(faces, n)
        sh = shift_stable(faces)
        f1 = fvec(sh, n)
        e1 = e_of(sh, pts)
        if f1 != f0 or e1 > e0 or e0 > d:
            Eres["ok"] = False
        del1 = e_of({F for F in sh if 1 not in F}, pts[1:]) <= d - 1
        supp = all(max(F) <= 2 * d + 1 for F in sh if len(F) >= 2)
        if not (del1 or supp):
            Eres["ok"] = False
        stats["deletion_branch"] += del1
        stats["support_branch"] += (not del1) and supp
        for t in range(n + 1):
            if f0[t] > target(d, t, b):
                Eres["ok"] = False
            stats["max_f"][t] = max(stats["max_f"][t], f0[t])
        stats["complexes"] += 1
    stats["B"] = [target(d, t, b) for t in range(n + 1)]
    Eres["runs"].append(stats)
res["checks"]["E_random_complexes"] = Eres

res["all_ok"] = okC and A["ok"] and B["ok"] and Dres["ok"] and Eres["ok"]
res["seconds"] = round(time.time() - T0, 1)
res["env"] = {"python": platform.python_version()}
res["script_sha256"] = hashlib.sha256(open(__file__, "rb").read()).hexdigest()
with open(OUT, "x", encoding="utf-8") as f:
    json.dump(res, f, indent=1)
print(json.dumps({"all_ok": res["all_ok"], "C": okC, "A": A["ok"], "A_candidates": A["candidates"], "B": B["ok"],
                  "D": Dres["ok"], "min_slack": Dres["min_slack_over_C(d,k)"], "maxpsD2": mx, "E": Eres["ok"],
                  "E_runs": [{k: r[k] for k in ("d", "complexes", "deletion_branch", "support_branch")} for r in Eres["runs"]],
                  "seconds": res["seconds"]}), flush=True)

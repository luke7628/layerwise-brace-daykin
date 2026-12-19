"""Supplementary checks for the 11-page layerwise Brace-Daykin manuscript.
Python 3.10+ standard library only. Run without -O. No project files needed.
"""
from math import comb
from time import perf_counter


def frontier(n, d):
    """Enumerate shifted complexes with e <= d. Return maximal layer vectors.
    Faces are masks in increasing numerical order. A one-point deletion and
    every downward shift decrease the mask, so all predecessors have been seen.
    reach[h] has bit U set iff some packing without singletons covers exactly U
    with saving h. For disjoint masks U, F the union mask is U + F.
    """
    N = 1 << n
    full = (1 << N) - 1
    faces = []
    for f in range(1, N):
        size = f.bit_count()
        if not 2 <= size <= d + 1:
            continue
        need = 0
        for i in range(n):
            if f >> i & 1:
                if size > 2:
                    need |= 1 << (f ^ (1 << i))
                for j in range(i):
                    if not f >> j & 1:
                        need |= 1 << (f ^ (1 << i) ^ (1 << j))
        free = sum(1 << u for u in range(N) if u & f == 0)
        faces.append((f, size-1, need, free))
    top, count = set(), 0

    def dominates(a, b):
        return all(x >= y for x, y in zip(a, b))

    def visit(start, seen, reach, sizes):
        nonlocal count
        count += 1
        b = n-d
        if 2*b >= 3*(d+1):
            for t in range(2, d+2):
                if sizes[t-2] != comb(d,t)+b*comb(d,t-1):
                    continue
                pairs = {f for f,c,_,_ in faces if c == 1 and seen >> f & 1}
                if t == 2 and 2*b == 3*(d+1) and all(f < 1 << (2*d+1) for f in pairs):
                    continue
                assert all(f & ((1 << d)-1) for f in pairs)
        extended = False
        for i in range(start, len(faces)):
            f, cost, need, free = faces[i]
            if seen & need != need:
                continue
            if any(reach[h] & free for h in range(d-cost+1, d+1)):
                continue
            new = reach.copy()
            for h in range(d-cost+1):
                new[h+cost] |= ((reach[h] & free) << f) & full
            sizes[cost-1] += 1
            visit(i+1, seen | (1 << f), new, sizes)
            sizes[cost-1] -= 1
            extended = True
        if not extended:
            v = tuple(sizes)
            if not any(dominates(w, v) for w in top):
                top.difference_update({w for w in top if dominates(v, w)})
                top.add(v)

    visit(0, 0, [1]+[0]*d, [0]*d)
    return count, sorted(top)


def layer_checks():
    for d, ns in ((1, (4,)), (2, (5, 6, 7)), (3, (6, 7, 8, 9)), (4, (9,))):
        for n in ns:
            count, top = frontier(n, d)
            print(f"d={d} n={n} shifted={count} frontier={top}", flush=True)
            if (d, n) == (4, 9):
                assert max(v[1] for v in top) == 35
            if 2*(n-d) >= 3*(d+1):
                assert top == [tuple(comb(d,t)+(n-d)*comb(d,t-1) for t in range(2,d+2))]


def check_excess(M=600):
    """Evaluate Proposition 4.4 by direct summation for every d,k up to M.
    Add c_j(l) x^j (1+x)^(d-j*l) to a coefficient list. The recurrence
    in Lemma 5.2 is used only for comparison, never to generate this list.
    """
    choose = [[1]]
    terms = [[] for _ in range(M+1)]
    for j in range(1, M+1):
        for ell in range(1, M//j+1):
            weight, rem = divmod(comb((j+1)*ell, j), j+1)
            assert rem == 0
            terms[j*ell].append((j, weight))
    sums = [0]*(M+1)
    csum = [0]*(M+1)
    for d in range(1, M+1):
        prev = choose[-1]
        choose.append([1]+[a+b for a,b in zip(prev, prev[1:])]+[1])
        E = [0]*(d+1)
        for q in range(1, d+1):
            tail = choose[d-q]
            for j, c in terms[q]:
                stop = j+len(tail)
                E[j:stop] = [a+c*x for a,x in zip(E[j:stop], tail)]
        for j, c in terms[d]:
            csum[j] += c
        for k in range(d, 0, -1):
            D = 2*E[k] - (d+1)*choose[d][k]
            assert D == k-1 if d == k else D <= (1-d%2)*choose[d][k]
            if k >= 2:
                rhs = (d+1)*choose[d][k]//(k+1)
                assert D == sums[k-1]+2*csum[k]-rhs
                if d > k:
                    assert D < (1-d%2)*choose[d][k]
                if k >= 3 and d > k:
                    assert D < 0 and k-2+2*csum[k] < rhs
            sums[k] += D
        if d >= 2:
            assert sums[2] <= 1
        if d % 150 == 0:
            print(f"direct sums through d={d} checked", flush=True)
    print("off-diagonal comparisons", M*(M-1)//2)


def check_voting():
    """Use the actual family, its pivotal edges and iterated intersections."""
    tested = 0
    for n in range(3, 13):
        for r in range(2, n):
            s = n-r
            if 2*(r+1) < 3*s:
                continue
            universe = (1 << n)-1
            core = (1 << (r+1))-1
            bd = {a for a in range(universe+1) if (a & core).bit_count() >= r}
            win = bd.copy()
            if (r, s) == (2, 2):
                win = {a for a in range(16) if a.bit_count() >= 3} | {9, 10, 12}
            elif s >= 2:
                win.remove(core ^ 1)
            for i in range(n):
                bit = 1 << i
                assert all(a | bit in win for a in win)
                assert any(a & bit == 0 for a in win)
                assert any(a ^ bit not in win for a in win if a & bit)
            minimal = {a for a in win if all(a ^ (1<<i) not in win
                       for i in range(n) if a >> i & 1)}
            possible = {universe}
            for _ in range(r):
                possible = {a & b for a in possible for b in minimal}
            assert 0 not in possible
            for k in range(n+1):
                loss = sum(a.bit_count() == k for a in bd)-sum(a.bit_count() == k for a in win)
                assert loss == int(k == r and s >= 2 and r >= 3)
            tested += 1
    print("no-dummy constructions checked", tested)



def check_inverse_shifts():
    """Enumerate all one-shift preimages up to relabelling the shifted pair.
    Common and absent neighbours stay fixed. Only exclusive neighbours
    of the receiving vertex have two possible assignments.
    """
    from functools import lru_cache
    from itertools import combinations
    tested = 0
    for n in range(4, 13):
        for d in range(1, n):
            b = n-d
            if 2*b < 3*(d+1):
                continue
            for kind in (["split", "clique"] if 2*b == 3*(d+1) else ["split"]):
                # Vertices 0 and 1 are the receiving and sending vertex.
                if kind == "split":
                    core = {0} | set(range(2, d+1))
                    target = {(u,v) for u,v in combinations(range(n),2)
                              if u in core or v in core}
                else:
                    core = {0} | set(range(2, 2*d+2))
                    target = set(combinations(sorted(core), 2))
                excl = [v for v in range(2,n) if (0,v) in target and (1,v) not in target]
                for mask in range(1 << len(excl)):
                    edges = target.copy()
                    for i, v in enumerate(excl):
                        if mask >> i & 1:
                            edges.remove((0,v))
                            edges.add((1,v))
                    nbr = [0]*n
                    for u,v in edges:
                        nbr[u] |= 1 << v
                        nbr[v] |= 1 << u

                    @lru_cache(None)
                    def matching(vertices):
                        if vertices == 0:
                            return 0
                        u = (vertices & -vertices).bit_length()-1
                        left = vertices ^ (1 << u)
                        val = matching(left)
                        choices = nbr[u] & left
                        while choices:
                            z = choices & -choices
                            val = max(val, 1+matching(left ^ z))
                            choices ^= z
                        return val
                    assert (matching((1 << n)-1) <= d) == (mask in (0, (1<<len(excl))-1))
                    tested += 1
    print("inverse shifts checked", tested)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run this script without Python optimization flags.")
    start = perf_counter()
    check_voting()
    check_inverse_shifts()
    layer_checks()
    check_excess()
    print("all passed in", round(perf_counter()-start, 1), "seconds")

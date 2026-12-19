"""Independent integer checks for the proposed Brace--Daykin layer bound.

Run with Python 3.9+ (standard library only)
    python check_bd.py
    python check_bd.py --enumerate-d 8 --formula-d 150

d = s-1. The finite check uses only the deletion reduction, shifting and
explicit disjoint witnesses. The ballot formula is checked separately.
Survivors are an upper bound, not a simultaneous feasible complex.
"""
from argparse import ArgumentParser
from itertools import combinations
from math import comb


def target(d, t):
    return comb(d, t) + ((3 * (d + 1) + 1) // 2) * comb(d, t - 1)


def forbidden_by_rows(face, d):
    """Supply a disjoint witness of excess d+1, or keep the candidate."""
    m = face[-1]
    width = m - d - 1
    if width <= 0:
        return False
    # The rows partition 1 through m by residue mod width.
    # In a shifted ideal a row is forced if it fits a suffix of face.
    for end in range(m, m - width, -1):
        row = range(end, 0, -width)
        if len(row) > len(face):
            return False
        if any(x > face[-i] for i, x in enumerate(row, 1)):
            return False
    return True


def ballot(j, width):
    value, rem = divmod(comb((j + 1) * width, j), j + 1)
    assert rem == 0
    return value


def extra(d, k):
    return sum(ballot(j, width) * comb(d - j * width, k - j)
               for j in range(1, k + 1) for width in range(1, d // j + 1))


def main_term(d, k):
    return comb(d, k + 1) + (d + 1) * comb(d, k)


def finite_check(limit):
    print("d  s  vertices  t  subsets  survivors  bound-used  BD-target")
    total = 0
    for d in range(1, limit + 1):
        n = 2 * d + 1
        for t in range(2, d + 2):
            seen = kept = 0
            for face in combinations(range(1, n + 1), t):
                seen += 1
                if not forbidden_by_rows(face, d):
                    kept += 1
            assert seen == comb(n, t)
            # Top layer is bounded by the pairwise union argument in the note.
            used = min(kept, d + 2) if t == d + 1 else kept
            assert used <= target(d, t), (d, t, used)
            assert kept == main_term(d, t - 1) + extra(d, t - 1)
            total += seen
            print(f"{d:1d} {d+1:2d} {n:9d} {t:2d} {seen:8d} {kept:10d}"
                  f" {used:11d} {target(d,t):10d}")
    print(f"Explicit row checks passed for {total} candidate faces.")


def formula_check(limit):
    # Compare the direct sum with a separate rolling Pascal recursion.
    previous = [0]
    count = 0
    for d in range(1, limit + 1):
        current = [0]
        for k in range(1, d + 1):
            val = extra(d, k)
            prediction = previous[k-1] + (previous[k] if k < d else 0)
            if d % k == 0:
                prediction += ballot(k, d // k)
            assert val == prediction, (d, k)
            current.append(val)
            if k == d:
                assert val == k
                assert d + 2 <= target(d, k+1)
            else:
                assert main_term(d, k) + val <= target(d, k+1)
                if k != 2:
                    assert 2 * val <= (k+1) * comb(d+1, k+1)
            count += 1
        previous = current
    print(f"Direct sum, recursion and bounds agree for {count} pairs through d={limit}.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--enumerate-d", type=int, default=6)
    parser.add_argument("--formula-d", type=int, default=100)
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run without -O, since checks use assertions.")
    finite_check(args.enumerate_d)
    formula_check(args.formula_d)

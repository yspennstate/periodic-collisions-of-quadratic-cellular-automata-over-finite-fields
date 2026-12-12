#!/usr/bin/env python3
"""For every binary rule of degree exactly two and diameter k <= 5, list the ring lengths n <= NMAX
at which the induced map F_n on cyclic words of length n is not injective.

A rule is given by its algebraic normal form on z_0..z_{k-1}; the constant term does not affect
injectivity and is taken to be 0. Diameter k means that some monomial contains z_0 and some
monomial contains z_{k-1}. Python 3, standard library only."""

import sys
from collections import Counter
from itertools import combinations
from multiprocessing import Pool

NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 16
WORKERS = int(sys.argv[2]) if len(sys.argv) > 2 else 8


def monomial_table(monomial, n):
    """Images of all words of length n under the map x -> (prod_{j in monomial} x_{i+j})_i, two bytes each."""
    out = bytearray(2 << n)
    for word in range(1 << n):
        v = 0
        for i in range(n):
            if all((word >> ((i + j) % n)) & 1 for j in monomial):
                v |= 1 << i
        out[2 * word] = v & 255
        out[2 * word + 1] = v >> 8
    return int.from_bytes(out, "little")


def setup(k):
    mons = [(j,) for j in range(k)] + list(combinations(range(k), 2))
    tables = {n: [monomial_table(m, n) for m in mons] for n in range(1, NMAX + 1)}
    return mons, tables


STATE = {}


def init(k):
    STATE["k"] = k
    STATE["mons"], STATE["tables"] = setup(k)


def lengths(rule):
    mons, tables = STATE["mons"], STATE["tables"]
    active = [j for j in range(len(mons)) if (rule >> j) & 1]
    bad = []
    for n in range(1, NMAX + 1):
        packed = 0
        for j in active:
            packed ^= tables[n][j]
        img = memoryview(packed.to_bytes(2 << n, "little")).cast("H")
        if len(set(img)) < (1 << n):
            bad.append(n)
    return rule, tuple(bad)


def rules(k):
    mons = [(j,) for j in range(k)] + list(combinations(range(k), 2))
    first_quad = k
    for rule in range(1 << len(mons)):
        active = [mons[j] for j in range(len(mons)) if (rule >> j) & 1]
        if not any(len(m) == 2 for m in active):
            continue
        used = {v for m in active for v in m}
        if 0 in used and k - 1 in used:
            yield rule


def main():
    print(f"NMAX={NMAX}")
    for k in range(2, 6):
        rs = list(rules(k))
        with Pool(WORKERS, initializer=init, initargs=(k,)) as pool:
            res = pool.map(lengths, rs, chunksize=64)
        pat = Counter(b for _, b in res)
        first = Counter(b[0] if b else None for _, b in res)
        per_n = Counter(n for _, b in res for n in b)
        ok4 = sum(1 for _, b in res if all(n in b for n in range(4, NMAX + 1, 4) if n >= k))
        even = sum(1 for _, b in res if all(n in b for n in range(2, NMAX + 1, 2) if n >= k))
        print(f"k={k} rules={len(rs)} first_length={dict(sorted(first.items(), key=lambda t: (t[0] is None, t[0] or 0)))}")
        print(f"k={k} rules_noninjective_at_n={dict(sorted(per_n.items()))}")
        print(f"k={k} every_multiple_of_4_from_k={ok4} every_even_from_k={even} distinct_patterns={len(pat)}")
        for b, c in sorted(pat.items(), key=lambda t: -t[1]):
            print(f"  pattern count={c} lengths={list(b)}")
        worst = [r for r, b in res if b and b[0] == max(x[0] for x in pat if x)]
        print(f"k={k} example_rules_with_largest_first_length (ANF bit masks over monomials "
              f"{[(j,) for j in range(k)] + list(combinations(range(k), 2))}): {worst[:4]}")
        sys.stdout.flush()
    print("ALL_DONE")


if __name__ == "__main__":
    main()

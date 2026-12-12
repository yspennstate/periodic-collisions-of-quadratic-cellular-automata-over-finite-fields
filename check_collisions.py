#!/usr/bin/env python3
"""Exhaustive small-ring collisions and a separate affine-system check."""

from collections import Counter
from itertools import combinations, product
from random import Random


SEED = 123
RING_LIMIT = 8
SAMPLE_COUNT = 48
SAMPLE_WIDTHS = (6, 8, 12, 16, 32)


def bit(word, i):
    return (word >> i) & 1


def ring_image(word, period, constant, linear, quadratic):
    """Direct evaluation using the ANF and periodic indexing."""
    image = 0
    for i in range(period):
        value = constant
        for j in linear:
            value ^= bit(word, (i + j) % period)
        for j, h in quadratic:
            value ^= bit(word, (i + j) % period) & bit(word, (i + h) % period)
        image |= value << i
    return image


def packed_monomial(monomial, period):
    outputs = bytearray(1 << period)
    for word in range(1 << period):
        for i in range(period):
            value = all(bit(word, (i + j) % period) for j in monomial)
            outputs[word] |= value << i
    return int.from_bytes(outputs, "little")


def exhaustive(width):
    monomials = [()] + [(j,) for j in range(width)]
    monomials += list(combinations(range(width), 2))
    first_quadratic = width + 1
    periods = range(1, RING_LIMIT + 1)
    tables = {
        n: [packed_monomial(monomial, n) for monomial in monomials]
        for n in periods
    }
    histogram = Counter()
    for rule in range(1 << first_quadratic, 1 << len(monomials)):
        active = [j for j in range(len(monomials)) if bit(rule, j)]
        for n in periods:
            packed = 0
            for j in active:
                packed ^= tables[n][j]
            images = packed.to_bytes(1 << n, "little")
            if len(set(images)) == len(images):
                continue
            seen = {}
            for y, image in enumerate(images):
                if image in seen:
                    x = seen[image]
                    break
                seen[image] = y
            constant = bit(rule, 0)
            linear = tuple(monomials[j][0] for j in active if 0 < j < first_quadratic)
            quadratic = tuple(monomials[j] for j in active if j >= first_quadratic)
            assert x != y
            assert ring_image(x, n, constant, linear, quadratic) == image
            assert ring_image(y, n, constant, linear, quadratic) == image
            histogram[n] += 1
            break
        else:
            raise AssertionError(f"no collision through period {RING_LIMIT}: {width=}, {rule=}")
    expected = (1 << first_quadratic) * ((1 << (len(monomials) - first_quadratic)) - 1)
    assert sum(histogram.values()) == expected
    print(f"exhaustive {width=} rules={expected} first_period_counts={dict(sorted(histogram.items()))}")


def power_at_least(n):
    return 1 << (n - 1).bit_length()


def solve_binary(rows):
    """Solve rows of the form (coefficient bit mask, right-hand side)."""
    pivots = {}
    for mask, rhs in rows:
        while mask:
            pivot = mask.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = mask, rhs
                break
            old_mask, old_rhs = pivots[pivot]
            mask ^= old_mask
            rhs ^= old_rhs
        else:
            assert rhs == 0, "inconsistent equations"

    solution = 0
    for pivot, (mask, rhs) in sorted(pivots.items()):
        value = rhs ^ (bin(mask & solution).count('1') % 2)
        solution |= value << pivot
    return solution


def check_periodic_bound(constant, linear, quadratic):
    r = max(h for _, h in quadratic)
    partners = tuple(j for j, h in quadratic if h == r)
    p = power_at_least(max(partners) - min(partners) + 1)
    n = p * power_at_least(r + 1)
    d_rows = []
    for i in range(p):
        mask = 0
        for j in partners:
            mask ^= 1 << ((i + j) % p)
        d_rows.append((mask, 1))
    d_short = solve_binary(d_rows)
    assert d_short
    assert all(bin(mask & d_short).count('1') % 2 == rhs for mask, rhs in d_rows)

    d = sum(d_short << i for i in range(0, n, p))
    rhs_word = ring_image(d, n, constant, linear, quadratic)
    if constant:
        rhs_word ^= (1 << n) - 1
    x_rows = []
    for i in range(n):
        mask = 0
        for j, h in quadratic:
            a, b = (i + j) % n, (i + h) % n
            mask ^= (bit(d, a) << b) ^ (bit(d, b) << a)
        x_rows.append((mask, bit(rhs_word, i)))
    x = solve_binary(x_rows)
    y = x ^ d
    assert x != y
    assert ring_image(x, n, constant, linear, quadratic) == ring_image(y, n, constant, linear, quadratic)
    return p, n


def boundary_cases():
    cases = (
        ("single partner", 0, (), ((0, 1),)),
        ("trailing affine slots and dummy gaps", 1, (2, 8), ((1, 4),)),
        ("even partner count", 0, (), ((0, 1), (0, 2), (1, 2))),
        ("four consecutive partners", 1, (7,), ((0, 4), (1, 4), (2, 4), (3, 4))),
    )
    for name, constant, linear, quadratic in cases:
        p, n = check_periodic_bound(constant, linear, quadratic)
        print(f"boundary {name!r} difference_period={p} common_period={n}")

    triangle = ((0, 1), (0, 2), (1, 2))
    for word in range(8):
        assert ring_image(word, 3, 0, (), triangle) ^ ring_image(word ^ 7, 3, 0, (), triangle) == 7
    assert ring_image(0, 3, 0, (), triangle) == ring_image(1, 3, 0, (), triangle)
    assert ring_image(0, 1, 0, (), ((0, 1),)) != ring_image(1, 1, 0, (), ((0, 1),))
    assert ring_image(0, 2, 0, (), ((0, 1),)) == ring_image(1, 2, 0, (), ((0, 1),))

    def patt(a, b, c, d):
        return b ^ (a & (c ^ 1) & d)

    for block in product((0, 1), repeat=7):
        first_application = [patt(*block[i:i + 4]) for i in range(4)]
        assert patt(*first_application) == block[2]
    assert all(x * x == x for x in range(2))
    print("boundary all-ones direction obstruction, ring-one exception, cubic involution, and non-multilinear identity verified")



def check_affine_lemma():
    for dimension in range(4):
        states = range(1 << dimension)
        iterations = power_at_least(dimension + 1)
        count = 0
        for columns in product(states, repeat=dimension):
            for translation in states:
                transition = []
                for state in states:
                    image = translation
                    for j, column in enumerate(columns):
                        if bit(state, j):
                            image ^= column
                    transition.append(image)
                for state in states:
                    image = state
                    for _ in range(iterations):
                        image = transition[image]
                    if image == state:
                        break
                else:
                    raise AssertionError(f"affine map lacks a fixed point of iterate {iterations}")
                count += 1
        assert count == 1 << (dimension * dimension + dimension)
        print(f"affine lemma {dimension=} maps={count} {iterations=}")


def sampled():
    generator = Random(SEED)
    for width in SAMPLE_WIDTHS:
        pairs = list(combinations(range(width), 2))
        largest_period = 0
        for trial in range(SAMPLE_COUNT):
            density = (0.05, 0.25, 0.5, 0.95)[trial % 4]
            quadratic = tuple(pair for pair in pairs if generator.random() < density)
            if not quadratic:
                quadratic = (generator.choice(pairs),)
            constant = generator.randrange(2)
            linear = tuple(j for j in range(width) if generator.randrange(2))
            midsize, period = check_periodic_bound(constant, linear, quadratic)
            assert midsize <= power_at_least(width)
            assert period <= power_at_least(width) ** 2
            largest_period = max(largest_period, period)
        print(f"sampled {width=} rules={SAMPLE_COUNT} largest_constructed_period={largest_period}")


if __name__ == "__main__":
    print(f"seed={SEED} exhaustive_widths=2..5 ring_lengths=1..{RING_LIMIT} sampled_widths={SAMPLE_WIDTHS}")
    for width in range(2, 6):
        exhaustive(width)
    boundary_cases()
    check_affine_lemma()
    sampled()
    print("all checks passed")

"""Exact tests for the ruled polynomial pieces in surfaces.tex.

The q=5 cases check finite identities, not the large-field estimates.
No packages are required. Run without -O so that assertions stay enabled.
"""
from collections import Counter, defaultdict
from itertools import combinations_with_replacement, product
from math import prod


def ordered_weight(triple):
    return (0, 1, 3, 6)[len(set(triple))]


def sum_mod(vectors, p):
    return tuple(sum(c) % p for c in zip(*vectors))


def data(kind, x, y):
    # tag, last offset, two middle offsets
    if kind == "cubic":
        return 0, x**3, (0, 0)
    if kind == "quadratic_tag":
        return x*x+y*y, 0, (x*y, x**3)
    if kind == "affine_tag":
        return 2+x-y, x**3+x*y-y**3, (x*y, y**3)
    if kind == "hyperplane":
        return 2+x-y, x*y-y**3+y*y, (x*y, y**3)
    raise ValueError(kind)


def points(kind, p):
    # Directly evaluate the whole parameterization. Here lambda = 1.
    for x, y, u in product(range(p), repeat=3):
        a, f, (g, h) = data(kind, x, y)
        yield (x, y, x*x % p, x*y % p, y*y % p, u, (x*u+g) % p,
               (y*u+h) % p, (a*u+f) % p)


def direct(kind, p):
    P = list(points(kind, p))
    assert len(set(P)) == p**3
    frequency = Counter()
    for triple in combinations_with_replacement(P, 3):
        frequency[sum_mod(triple, p)] += ordered_weight(triple)
    assert sum(frequency.values()) == p**9
    return len(frequency), sum(n*n for n in frequency.values())


def matrix_rank(columns, p):
    basis = {}
    for col in columns:
        v = [x % p for x in col]
        for i in range(len(v)):
            if not v[i]:
                continue
            if i in basis:
                v = [(x-v[i]*y) % p for x, y in zip(v, basis[i])]
            else:
                inv = pow(v[i], -1, p)
                basis[i] = [x*inv % p for x in v]
                break
    return len(basis)


def by_rank(kind, p):
    # Partition triples of planar parameters by their five low outputs.
    groups = defaultdict(list)
    for triple in combinations_with_replacement(product(range(p), repeat=2), 3):
        low = sum_mod([(x, y, x*x, x*y, y*y) for x, y in triple], p)
        cols, shift = [], []
        for x, y in triple:
            tag, f, (g, h) = data(kind, x, y)
            cols.append((1, x, y, tag))
            shift.append((0, g, h, f))
        groups[low].append((ordered_weight(triple), cols, sum_mod(shift, p)))
    energy = Counter()
    total = consistent = 0
    for group in groups.values():
        for (m, a, u), (n, b, v) in product(group, repeat=2):
            total += m*n
            cols = a+b  # negating a column preserves both ranks
            d = matrix_rank(cols, p)
            if matrix_rank(cols+[tuple(x-y for x, y in zip(v, u))], p) == d:
                consistent += m*n
                energy[d] += m*n*p**(6-d)
    return total, consistent, tuple(energy[d] for d in range(1, 5))


def det3(rows):
    (a, b, c), (d, e, f), (g, h, i) = rows
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)


def character(x, p):
    s = pow(x, (p-1)//2, p)
    return -1 if s == p-1 else s


def dot(a, b, weights, p):
    return sum(x*y*w for x, y, w in zip(a, b, weights)) % p


def gram_test(weights, p):
    # Enumerate the two other columns after fixing the first column to 1.
    # For the standard triangle the columns are 1, e_2, e_3. Group by
    # sign of determinant. No orbit parametrization is used for enumeration.
    one = (1, 1, 1)
    w, a, b = [x % p for x in weights]
    s = (w+a+b) % p
    N = ((s, a, b), (a, a, 0), (b, 0, b))
    assert det3(N) % p == prod(weights) % p != 0
    grid = list(product(range(p), repeat=3))
    def columns(target):
        return [z for z in grid if dot(z, one, weights, p) == target
                and dot(z, z, weights, p) == target]
    counts, planes = Counter(), defaultdict(set)
    for x, y in product(columns(a), columns(b)):
        if dot(x, y, weights, p):
            continue
        d = det3((one, x, y)) % p
        assert d in (1, p-1)
        counts[d] += 1
        tags = tuple((u*u+v*v) % p for u, v in zip(x, y))
        inv = pow(d, -1, p)
        c, l, r = [det3(M)*inv % p for M in
                   ((tags, x, y), (one, tags, y), (one, x, tags))]
        assert all((c+l*u+r*v-z) % p == 0 for u, v, z in zip(x, y, tags))
        residual = -sum(l*u*v+r*u**3 for u, v in zip(x, y)) % p
        planes[d].add((c, l, r, residual))
        # Check a high equation with the actual offsets for each triangle.
        us = (3, 2, 7)
        high = sum_mod([(t, t*u+u*v, t*v+u**3, t*z)
                        for u, v, z, t in zip(x, y, tags, us)], p)
        assert (c*high[0]+l*high[1]+r*high[2]+residual-high[3]) % p == 0
    kind = character(-s*prod(weights), p)
    expected = p-kind  # split torus, nonsplit torus, or additive group
    assert counts == {1: expected, p-1: expected}
    return kind, expected, tuple(len(planes[d]) for d in (1, p-1))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions are required. Run without -O.")
    for k in ("cubic", "quadratic_tag", "affine_tag", "hyperplane"):
        coverage, energy = direct(k, 5)
        total, consistent, ranks = by_rank(k, 5)
        assert sum(ranks) == energy
        if k == "hyperplane":
            assert coverage <= 5**8 and energy >= 5**10
        print(k, "q=5", "covered", coverage, "E3", energy,
              "low pairs", total, "consistent", consistent,
              "E3 by rank 1..4", ranks)
    for prime in (19, 23):
        seen = set()
        for weights in ((1, 1, 1), (1, 1, -1), (1, 1, -2), (1, 2, 5)):
            sign, size, counts = gram_test(weights, prime)
            seen.add(sign)
            print("q", prime, "weights", weights, "type", sign,
                  "per component", size, "distinct planes", counts)
        assert seen == {-1, 0, 1}
    print("PASS: direct and rank energies agree, Gram fibers and high equations checked")

"""Exact checks for both square classes, several degrees and block actions.
Run with python -B checks/degrees.py from the repository root.
"""
from itertools import permutations, product
from math import prod
from random import Random

from degeneration import chi, diff, ev, interp, lin, square, table


def choose_frame(p, b, rng):
    one = (1, 1, 1)
    while True:
        a, c = rng.randrange(1, p), rng.randrange(1, p)
        weights = a, c, (-a-c) % p
        if chi(-prod(weights), p) == chi(b, p):
            break

    def pair(v, w):
        return sum(a*x*y for a, x, y in zip(weights, v, w)) % p

    u = (c, -a, 0)
    r = next(i for i in range(1, p) if pair(u, u)*i*i % p == b)
    A = lin(p, (r, u))
    B = (0, 0, pow(weights[2], -1, p))
    B = lin(p, (1, B), (-pair(B, A)*pow(b, -1, p), A))
    B = lin(p, (1, B), (-pair(B, B)*pow(2, -1, p), one))
    frame = (one, A, B)
    assert [[pair(v, w) for w in frame] for v in frame] == [
        [0, 0, 1], [0, b, 0], [1, 0, 0]]
    return weights, A, B


def one_grid(p, b, d, kind, rng, collinear):
    weights, A, B = choose_frame(p, b, rng)

    def vec(n):
        return tuple(rng.randrange(p) for _ in range(n))

    if collinear:
        Z = (1, rng.randrange(p))
        V, W = (0, 0), lin(p, (-2*b, Z))
    else:
        Z = vec(2)
        while True:
            V, W = vec(2), vec(2)
            if (V[0]*W[1]-V[1]*W[0]) % p:
                break
    while True:
        c, e, f = [vec(d+1) for _ in range(3)]
        if kind == 1:
            forms = (c, e, f) if collinear else (c, e, (0,)*(d+1))
        elif kind == 2:
            forms = c, e, lin(p, (-1, c), (-1, e))
        else:
            forms = tuple(lin(p, (a, c)) for a in weights)
        F = lin(p, *zip((1, 1, 1), forms))
        G = lin(p, *zip(A, forms))
        if ev((F, G, c)[kind-1], W, p):
            break
    assert bool(any(F)) == (kind == 1)
    assert kind < 3 or not any(G)
    lower = [vec(d) for _ in range(3)]
    T = lin(p, (b, square(V)), (1, square(lin(p, (1, Z), (1, W)))),
            (-1, square(Z)), (-1, square(W)))
    invb, inv2b = pow(b, -1, p), pow(2*b, -1, p)
    # z^(3d) times a residual with terms of degrees d and d-1
    # has z-degree at most 2d+1. The t-degree is at most 2d.
    tabz, tabt, tabc = (table(n, p) for n in (2*d+2, 2*d+1, d+1))
    rows, expected_values, direct = [], [], []
    for t in range(2*d+1):
        Y = lin(p, (1, Z), (t, V), (-t*t*inv2b, W))
        R = lin(p, (1, V), (-t*invb, W))
        values = []
        for z in range(2*d+2):
            X = [lin(p, (1, Y), (z*a, R), (z*z*b0, W))
                 for a, b0 in zip(A, B)]
            assert lin(p, *zip(weights, X)) == lin(p, (z*z, W))
            assert lin(p, *zip(weights, map(square, X))) == lin(p, (z*z, T))
            values.append(sum(ev(h, x, p)+z**3*ev(l, x, p)
                              for x, h, l in zip(X, forms, lower)) % p)
        rows.append(interp(values, tabz, p))
        if kind == 1:
            expected_values.append(ev(F, Y, p))
        elif kind == 2:
            expected_values.append(ev(G, Y, p))
        else:
            def extract(direction, j):
                values = [ev(c, lin(p, (1, Y), (r, direction)), p)
                          for r in range(d+1)]
                return interp(values, tabc, p)[j]
            expected_values.append((extract(W, 1)+b*extract(R, 2)) % p)
        if collinear:
            a = 1+t*t
            direct.append((ev(F, Z, p)*a**d,
                           2*d*ev(G, Z, p)*t*a**(d-1),
                           2*b*d*ev(c, Z, p)*a**(d-2)*((d-2)*t*t-1))[kind-1] % p)
    expected = interp(expected_values, tabt, p)
    if kind == 2:
        expected = diff(expected, p)+[0]
    if collinear:
        assert expected == interp(direct, tabt, p)
    polys = [interp(row, tabt, p) for row in zip(*rows)]
    assert all(not any(row) for row in polys[:kind-1])
    assert polys[kind-1] == expected
    deg = 2*d+1-kind
    assert expected[deg] and all(not any(h[deg+1:]) for h in polys)


def block_cosets(k):
    # Pairs of letters are (2i,2i+1). Use a 4-cycle on each two blocks.
    letters = tuple(range(2*k))
    generators = []
    for i, j in product(range(k), repeat=2):
        if i >= j:
            continue
        g = list(letters)
        g[2*i:2*i+2] = (2*j, 2*j+1)
        g[2*j:2*j+2] = (2*i+1, 2*i)
        generators.append(tuple(g))

    def compose(g, h):
        return tuple(g[i] for i in h)

    group, todo = {letters}, [letters]
    while todo:
        a = todo.pop()
        for g in generators:
            h = compose(g, a)
            if h not in group:
                group.add(h)
                todo.append(h)
    cosets, seen, least = 0, set(), len(group)
    for perm in permutations(letters):
        if perm in seen:
            continue
        moves_all = 0
        cosets += 1
        for g in group:
            row = compose(g, perm)
            assert row not in seen
            seen.add(row)
            moves_all += all(i != x for i, x in enumerate(row))
        least = min(least, moves_all)
    assert least > 0
    print("pairs", k, "group", len(group), "cosets", cosets, "minimum derangements", least)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions are required. Run without -O.")
    rng = Random(119219)
    for p in (59, 103):
        ns = next(a for a in range(2, p) if chi(a, p) == -1)
        for b in (1, ns):
            count = 0
            for d, kind, collinear in product(range(3, 13), (1, 2, 3), (False, True)):
                assert p > 4*d+6
                one_grid(p, b, d, kind, rng, collinear)
                count += 1
            print("p", p, "b", b, "chi", chi(b, p), "degrees 3..12, grids", count)
    for k in range(2, 5):
        block_cosets(k)
    print("PASS: both signs, leading terms, collinear polynomials, small cosets")

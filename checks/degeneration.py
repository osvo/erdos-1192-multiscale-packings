"""Exact finite checks for the cubic specialization, using interpolation.
The asymptotic and Galois arguments are independent of these samples.
"""
from itertools import product, permutations
from math import prod
from random import Random


def chi(a, p):
    u = pow(a, (p-1)//2, p)
    return u if u < 2 else -1


def lin(p, *terms):
    return tuple(sum(s*v[i] for s, v in terms) % p for i in range(len(terms[0][1])))


def square(x):
    a, b = x
    return a*a, a*b, b*b


def frame(lam, p):
    one = (1, 1, 1)
    def dot(x, y):
        return sum(a*b*c for a, b, c in zip(x, y, lam)) % p
    assert dot(one, one) == 0 and chi(-prod(lam), p) == 1
    v = (lam[1], -lam[0], 0)
    r = next(z for z in range(1, p) if dot(v, v)*z*z % p == 1)
    A = lin(p, (r, v))
    w = (0, 0, pow(lam[2], -1, p))
    w = lin(p, (1, w), (-dot(w, A), A))
    B = lin(p, (1, w), (-dot(w, w)*pow(2, -1, p), one))
    basis = (one, A, B)
    assert [[dot(u, v) for v in basis] for u in basis] == [
        [0, 0, 1], [0, 1, 0], [1, 0, 0]]
    return A, B


def table(n, p):
    # Column j contains the coefficients of the Lagrange polynomial for j.
    cols = []
    for j in range(n):
        col = [1]
        for k in range(n):
            if k != j:
                inv = pow(j-k, -1, p)
                col = [(x-k*y)*inv % p for x, y in zip([0]+col, col+[0])]
        cols.append(col)
    return tuple(zip(*cols))


def interp(values, basis, p):
    return [sum(x*y for x, y in zip(row, values)) % p for row in basis]


def ev(f, x, p):
    a, b = x
    return sum(c*a**j*b**(len(f)-1-j) for j, c in enumerate(f)) % p


def diff(f, p):
    return [i*f[i] % p for i in range(1, len(f))]


def example(lam, p, rng, kind):
    A, B = frame(lam, p)
    def vec(n):
        return tuple(rng.randrange(p) for _ in range(n))
    Z = vec(2)
    while True:
        V, W = vec(2), vec(2)
        if (V[0]*W[1]-V[1]*W[0]) % p:
            break
    while True:
        u, v, w = [vec(4) for _ in range(3)]
        if kind == 2:
            w = lin(p, (-1, u), (-1, v))
        cubics = [lin(p, (a, u)) for a in lam] if kind == 3 else [u, v, w]
        F = lin(p, *zip((1, 1, 1), cubics))
        G = lin(p, *zip(A, cubics))
        if kind == 3:
            assert not any(F) and not any(G)
        if all(any(f) for f in cubics) and ev((F, G, u)[kind-1], W, p):
            break
    quadratics = [vec(3) for _ in range(3)]
    T = lin(p, (1, square(V)), (1, square(lin(p, (1, Z), (1, W)))),
            (-1, square(Z)), (-1, square(W)))
    tabz, tabt, tabc = [table(m, p) for m in (8, 7, 4)]
    rows, leading, check_g, check_c = [], [], [], []
    for t in range(7):
        Y = lin(p, (1, Z), (t, V), (-t*t*pow(2, -1, p), W))
        U = lin(p, (1, V), (-t, W))
        values = []
        for z in range(8):
            X = [lin(p, (1, Y), (z*a, U), (z*z*b, W)) for a, b in zip(A, B)]
            assert lin(p, *zip(lam, X)) == lin(p, (z*z, W))
            assert lin(p, *zip(lam, map(square, X))) == lin(p, (z*z, T))
            values.append(sum(ev(f, x, p)+z**3*ev(g, x, p)
                              for x, f, g in zip(X, cubics, quadratics)) % p)
        rows.append(interp(values, tabz, p))
        if kind == 1:
            leading.append(ev(F, Y, p))
        elif kind == 2:
            check_g.append(ev(G, Y, p))
        else:
            def coeff(direction, k):
                return interp([ev(u, lin(p, (1, Y), (i, direction)), p)
                               for i in range(4)], tabc, p)[k]
            leading.append((coeff(W, 1)+coeff(U, 2)) % p)
            check_c.append(3*ev(u, U, p) % p)
    polys = [interp(a, tabt, p) for a in zip(*rows)]
    assert all(not any(row) for row in polys[:kind-1])
    expected = (diff(interp(check_g, tabt, p), p)+[0] if kind == 2
                else interp(leading, tabt, p))
    assert polys[kind-1] == expected
    degree = 7-kind
    assert expected[degree] and all(not any(f[degree+1:]) for f in polys)
    if kind == 3:
        assert diff(expected, p)+[0] == interp(check_c, tabt, p)


def signs(p):
    count = 0
    for weights in ((1, 1, 1), (2, 2, -1)):
        if chi(-sum(weights)*prod(weights), p) != -1:
            continue
        # Search the orthogonal plane for a nonzero null vector.
        for x, y in product(range(p), repeat=2):
            z = -(weights[0]*x+weights[1]*y)*pow(weights[2], -1, p) % p
            if sum(a*b*b for a, b in zip(weights, (x, y, z))) % p == 0:
                assert x == y == z == 0
        count += 1
    assert count == 1
    return count


def permutation_checks():
    perms = list(permutations(range(5)))
    def even(g):
        return sum(g[i] > g[j] for i in range(5) for j in range(i+1, 5)) % 2 == 0
    A = [g for g in perms if even(g)]
    def compose(g, h):
        return tuple(g[x] for x in h)
    assert len(A) == 60
    commuting = [g for g in perms if all(compose(g, h) == compose(h, g) for h in A)]
    assert commuting == [tuple(range(5))]
    choices = {True: set(), False: set()}
    for g in perms:
        choices[even(g)].add(sum(all(x != i for i, x in enumerate(compose(g, h)))
                                 for h in A))
    assert choices == {True: {24}, False: {20}}
    print("A5 corrections per even, odd lift:", 24, 20)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions are required. Run without -O.")
    rng = Random(1192)
    for p in (19, 23, 31, 43, 59):
        count = signs(p)
        weights = [(a, b, (-a-b) % p) for a, b in product(range(1, p), repeat=2)
                   if chi(a*b*(a+b), p) == 1]
        assert len(weights) == (p-1)*(p-2)//2
        for lam in weights:
            frame(lam, p)
        for kind in (1, 2, 3):
            for _ in range(30):
                example(rng.choice(weights), p, rng, kind)
        print("p", p, "nonsplit choices", count, "normalized frames", len(weights),
              "polynomial grids 30+30+30")
    permutation_checks()
    print("PASS: Gram scaling, three leading polynomials, quartic derivative, permutations")

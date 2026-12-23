"""Finite examples for Sections 4 and 5. Python 3.10+, standard library.

Small initial groups are checked directly for distinct coverage. The sufficient
large-prime initialization in the proof is unnecessary for these test cases.
The independent integer counts below are not used as lemmas in the paper.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product


def check(ok, msg):
    if not ok:
        raise AssertionError(msg)


def add_tuple(points, n):
    return tuple(sum(c) % n for c in zip(*points))


def encode(x, n):
    return sum(d * n**j for j, d in enumerate(x))


def sq(h):
    return sum(v*v for v in h.values())


def energy_from_ranks(B, ell, r, a, p):
    grouped = defaultdict(list)
    for row in product(B, repeat=a):
        grouped[add_tuple(row, ell)].append(frozenset(row))
    supports = Counter(len(left | right) for rows in grouped.values()
                       for left in rows for right in rows)
    return sum(count * p**(2*a-min(r, d)) for d, count in supports.items())


def lifted(ell, r, p, collapse=False):
    B = list(product(range(ell), repeat=r))
    check(len({add_tuple(row, ell) for row in combinations(B, r)}) == ell**r,
          "distinct base coverage")
    require = pow(ell, -1, p)
    # Solve x = b (mod ell) and x = u*t^j (mod p), coordinate by coordinate.
    def lift(b, t, u):
        return tuple(c + ell*((u*pow(t, j, p)-c)*require % p)
                     for j, c in enumerate(b))
    blocks = [[lift(b, 0 if collapse else t, u) for u in range(p)]
              for t, b in enumerate(B)]
    return B, blocks


def check_integer_interval(n, r, encoded, witness):
    Q = n**r
    Y = (8*r+8)*Q
    b = Y//(2*r)
    corrections = {q*Q-sum(d*n**(j+1) for j, d in enumerate(digits))
                   for q in range(2*Y//Q+1)
                   for digits in product(range(r), repeat=r)}
    V = {b+x+h for x in encoded for h in corrections if h >= 0}
    check(0 < min(V) and max(V) <= 3*Y, "support")
    for target in range(Y, 2*Y):
        sample = witness[(target-r*b) % Q]
        # Use the original r-tuple except for a correction in its first entry.
        first = target-(r-1)*b-sum(sample[1:])
        check(first in V, "missing integer")
    print("covered integer interval", Y, 2*Y-1, "| block size", len(V))


def test_lift(ell, r, p):
    B, blocks = lifted(ell, r, p)
    A = [x for block in blocks for x in block]
    n = ell*p
    enc = {x: encode(x, n) for x in A}
    check(len(set(enc.values())) == len(B)*p, "injectivity")
    witness = {}
    for a in range(1, r+1):
        hist, ordinary = Counter(), Counter()
        lifts = defaultdict(set)
        for row in product(A, repeat=a):
            out = add_tuple(row, n)
            h = tuple(enc[x] for x in row)
            hist[out] += 1
            ordinary[sum(h)] += 1
            lifts[sum(h)].add(out)
            if a == r and len(set(row)) == r:
                witness.setdefault(encode(out, n), h)
        predicted = energy_from_ranks(B, ell, r, a, p)
        check(sum(hist.values()) == len(A)**a and sq(hist) == predicted, "rank formula")
        check(max(map(len, lifts.values())) <= a**r and sq(ordinary) <= a**r*predicted,
              "integer carry accounting")
        print("lift | r", r, "| a", a, "| modular", predicted, "| integer", sq(ordinary))
    check(len(witness) == n**r, "distinct lifted coverage")
    check_integer_interval(n, r, set(enc.values()), witness)
    _, bad = lifted(ell, r, p, collapse=True)
    check(all(z[1] % p == 0 for L in bad for z in L),
          "negative control should lose the second coordinate")
    for k in range(1, p+1):
        packets = [row[j:j+k] for row in blocks for j in range(0, p-k+1, k)]
        check(len(packets)*4*k >= len(A), "number of packets")
        check(len({x for row in packets for x in row}) == k*len(packets), "disjointness")
        # Check repeated and distinct boxes by directly adding the doubled sets.
        for idx in ([0]*r, range(r), range(len(packets)-r, len(packets))):
            out = {(0,)*r}
            for i in idx:
                doubled = {add_tuple((x, y), n) for x in packets[i] for y in packets[i]}
                out = {add_tuple((x, y), n) for x in out for y in doubled}
            check(len(out) <= (2*k)**r, "packet double")


def test_intermediate_sizes():
    # Labels (base point, first parameter, second parameter) in lexicographic
    # order. Test every integer k across the boundary of two successive lifts.
    b, p, q = 8, 11, 89
    s = b*p*q
    for k in range(1, p*q+1):
        prime, later = (q, 1) if k <= q else (p, q)
        h = (k+later-1)//later
        starts = [base+pos*later for base in range(0, s, prime*later)
                  for pos in range(0, prime-h+1, h)]
        check(4*k*len(starts) >= s, "packet quota")
        check(all(x+k <= y for x, y in zip(starts, starts[1:])) and starts[-1]+k <= s,
              "overlapping descendants")
        check(all(x//(prime*later) == (x+k-1)//(prime*later) for x in starts),
              "different ancestors")
        check(2*h*later <= 4*k, "intermediate length")
    print("two steps | packet sizes tested", p*q)


def hist(A, a, mod=None):
    v = Counter({0: 1})
    for _ in range(a):
        w = Counter()
        for x, z in v.items():
            for y in A:
                w[(x+y) % mod if mod else x+y] += z
        v = w
    return v


def check_rotation():
    # Exact joint selection in a small prime group. For d^3 use d^2 in this
    # finite test, a rational majorant of d^(3/2) on the finite range only.
    P, r = 101, 3
    H = sorted({j*5**i % P for i in range(r) for j in range(5)})
    W = [2, 7, 11, 15, 26, 49, 82, 105, 129, 201, 260]
    u = len(H)
    check(len(hist(H, r, P)) == P, "small cyclic model")
    old = {a: hist(W, r-a) for a in range(1, r)}
    totals, by_d, candidates = Counter(), Counter(), []
    for t in range(1, P):
        U = [x*t % P for x in H]
        check(len(hist(U, r, P)) == P, "dilated coverage")
        score = F()
        for d in range(1, 5):
            off = sq(Counter(v % (d**r) for v in U))-u
            check(off >= 0, "negative off-diagonal")
            score += F(d*d*off, u*u)
            by_d[d] += off
        for a in range(1, r):
            new = hist(U, a)
            mixed = Counter()
            for x, vx in new.items():
                for y, vy in old[a].items():
                    mixed[x+y] += vx*vy
            check(sum(mixed.values()) == u**a*len(W)**(r-a), "mass of mixed count")
            totals[a] += sq(mixed)
            score += F(sq(mixed), P)
        candidates.append((score, t))
    for d in by_d:
        check(by_d[d]*d**r <= (P-1)*2*u*u, "off-diagonal average")
    for a in totals:
        width = (r-a)*(max(W)-min(W))//P
        upper = (P-1)*(2*width+1)*sq(hist(H, a, P))*sq(old[a])
        upper += u**(2*a)*len(W)**(2*(r-a))
        check(totals[a] <= upper, "mixed average")
    val, t = min(candidates)
    check((P-1)*val <= sum(v for v, _ in candidates), "simultaneous choice")
    print("prime", P, "| cyclic subset size", u, "| joint minimizing multiplier", t)


def spacing(r, p):
    def point(t, u):
        return tuple([pow(t, i+1, p) for i in range(r)] +
                     [u*pow(t, i, p) % p for i in range(r)])
    A = [point(t, u) for t in range(p) for u in range(p)]
    E = sq(Counter(add_tuple(z, p) for z in product(A, repeat=r)))
    Z = sq(hist([encode(x, 2*r*p) for x in A], r))
    check(Z <= E, "energy increased after carry-free encoding")
    k = 1
    while k <= p:
        packets = [A[i*p+j:i*p+j+k] for i in range(p) for j in range(0, p-k+1, k)]
        check(2*k*len(packets) >= p*p, "geometric quota")
        for B in packets:
            check(len({add_tuple(z, p) for z in product(B, repeat=2)}) <= 2*k,
                  "geometric modular doubling")
            check(len(hist([encode(x, 2*r*p) for x in B], 2)) <= 2**(2*r+1)*k,
                  "geometric integer doubling")
        k *= 2
    print("spacing | r", r, "| p", p, "| modular", E, "| integer", Z)
    return E, Z


if __name__ == "__main__":
    test_lift(3, 2, 11)
    test_lift(2, 3, 11)
    test_intermediate_sizes()
    check_rotation()
    for r, p, E, Z in [(2, 3, 189, 161), (2, 5, 1625, 1361),
                        (2, 7, 6517, 5425), (3, 5, 173125, 111697)]:
        check(spacing(r, p) == (E, Z), "independent spacing counts")
    print("PASS construction")

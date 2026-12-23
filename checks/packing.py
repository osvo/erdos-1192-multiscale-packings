"""Exact finite checks of the packing estimate, using the Walsh characters.

Python 3.10+ standard library. The tests work also when Python disables asserts.
They check examples and bookkeeping, not the universal theorem.
"""
from fractions import Fraction as F
from itertools import product
from random import Random


def check(ok, msg):
    if not ok:
        raise AssertionError(msg)


def walsh(a):
    """Unnormalized Fourier transform on (Z/2)^d, indexed by binary words."""
    t = list(a)
    h = 1
    while h < len(t):
        for base in range(0, len(t), h * 2):
            for j in range(base, base + h):
                u, v = t[j], t[j+h]
                t[j], t[j+h] = u+v, u-v
        h *= 2
    return t


def indicator(B, N):
    v = [0]*N
    for x in B:
        v[x] += 1
    return v


def direct_energy(A, N, r):
    counts = [1] + [0]*(N-1)
    for _ in range(r):
        out = [0]*N
        for d, w in enumerate(counts):
            if w:
                for a in A:
                    out[d ^ a] += w
        counts = out
    return sum(x*x for x in counts)


def exact_tiny():
    # One full mixed example with omissions, overlaps, and unequal weights.
    # The weighted counts below are all evaluated over the rationals.
    N, A, r, k = 16, (0, 1, 2, 4, 6, 7, 10, 15), 3, 2
    s = len(A)
    families = [
        [((0, 1), F(1, 2)), ((1, 2), F(1, 2)), ((4, 6), F(1))],
        [((1, 4), F(2, 3)), ((4, 7), F(1, 3)), ((10, 15), F(1))],
        [((2, 6), F(1)), ((0, 15), F(1, 5)), ((7, 15), F(4, 5))],
    ]
    for fam in families:
        check(all(sum(w for B, w in fam if x in B) <= 1 for x in A), "packing")
    score = F()
    exact = F()
    for box in product(*families):
        wt, hist = F(1), [1]+[0]*(N-1)
        for B, w in box:
            wt *= w
            for _ in range(2):
                hist = [sum(hist[v ^ b] for b in B) for v in range(N)]
        size = sum(v > 0 for v in hist)
        score += wt * F(k**(2*r), s**r * size)
        exact += wt * F(sum(v*v for v in hist), s**r*k**(2*r))
    value = [F(1)]*N
    for fam in families:
        transforms = [(walsh(indicator(B, N)), w) for B, w in fam]
        for x in range(N):
            value[x] *= sum(w * F(h[x]**4, s*s*k*k) for h, w in transforms)
    check(score <= exact == s**r*sum(value)/N, "Cauchy or Fourier normalization")
    print("mixed boxes | support score", score, "| collision score", exact)


def make_level(A, N, r, m, rng, den):
    # den unrelated partial partitions are superposed with weight 1/den.
    s, k = len(A), len(A)//m
    a, b, f = [[0]*N for _ in range(3)]
    u = [0]*(s*s)
    for h in range(den):
        indices = list(range(s))
        rng.shuffle(indices)
        for j in range(m):
            if h and j % 7 == 2:
                continue
            B = indices[j*k:(j+1)*k]
            for x in B:
                for y in B:
                    u[x*s+y] += 1
            spec = walsh(indicator([A[i] for i in B], N))
            for t, v in enumerate(spec):
                a[t] += v**2
                b[t] += v**4
                f[t] += v**(2*r)
    # All three normalized by den*s^2. In addition divide b by k^2,
    # and f by k^(2r-2). Pair weights u still have denominator den.
    check(max(u) <= den, "packing bound")
    diff = [0]*N
    for j, x in enumerate(A):
        for i, y in enumerate(A):
            diff[x ^ y] += u[j*s+i]
    check(walsh(diff) == a, "pair Fourier identity")
    check(all(v**(r-1) <= u0**(r-2)*z for u0, v, z in zip(a, b, f)),
          "pointwise interpolation")
    check(max(a)*m <= den*s*s, "mass")
    return m, k, a, b, f, u


def test_chain(r, seed):
    N, s, den = 1024, 256, 3
    rng = Random(seed)
    A = rng.sample(range(N), s)
    check(walsh(walsh(indicator(A, N))) == [N*x for x in indicator(A, N)], "Walsh")
    energy = direct_energy(A, N, r)
    C = F(energy, s**r)
    h = [z*z for z in walsh(indicator(A, N))]  # denominator s^2
    check(sum(z**r for z in h) == N*energy, "energy")
    levels = [make_level(A, N, r, m, rng, den) for m in (2, 4, 16, 256)]
    total = F()
    H = den*s*s
    norm = F(s**r, N*H**r)
    for parity in (0, 1):
        chain = levels[parity::2]
        reserved = [0]*(s*s)
        charged = [0]*(s*s)
        cost = F()
        n = None
        for m, k, a, b, f, u in reversed(chain):
            v = [max(0, x-y) for x, y in zip(u, reserved)]
            reserved = [x+y for x, y in zip(u, reserved)]
            charged = [x+y for x, y in zip(v, charged)]
            check(max(charged) <= den, "pointwise disjoint charging")
            diff = [0]*N
            for j, x in enumerate(A):
                for i, y in enumerate(A):
                    diff[x ^ y] += v[j*s+i]
            d = walsh(diff)
            check(norm*sum(x**r for x in a) <= C, "pair bound")
            check(F(s**r*sum(f), N*H*k**(2*r-2)) <= C*m**(2*r-2), "cell bound")
            low = 0
            for x, y, z in zip(a, d, b):
                check(abs(x-y)*(n or 1) <= (2*H if n else 0), "lost mass")
                if n is None or x*n >= 4*H:
                    check(z**r <= 4*y*y*x**(r-2)*k**(2*r), "high region")
                else:
                    low += z**r
            low = norm*low / k**(2*r)
            check(low <= (4*C*m*m/n if n else 0), "low region")
            cost += norm*sum(y*y*x**(r-2) for x, y in zip(a, d))
            Z = norm*sum(z**r for z in b)/k**(2*r)
            check(sum((den*z-x)*v**(r-1) for z, x, v in zip(h, a, b)) >= 0,
                  "nonnegative inverse transform")
            shell = sum(z**r for z in h
                        if z*m**(r+1) >= s**2 and m*z*z <= s**4)
            I = F(shell, N*s**r)
            residual = Z-I-r*C/m
            check(residual <= 0 or residual**2*m**(r-1) <= (r*C)**2,
                  "localized energy")
            total += Z
            n = m
        check(cost <= C, "total charge")
    check(total <= 10*C, "summation bound")
    print("Walsh | r", r, "| seed", seed, "| E_r", energy,
          "| exact collision score / C", total/C)


if __name__ == "__main__":
    exact_tiny()
    for order in (2, 3, 4, 5):
        test_chain(order, 119200+order)
    print("PASS packing")

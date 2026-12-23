"""Exact finite checks of the prediction argument (Python 3.10+).

The group (Z/4)^2 allows complex characters and arbitrary signs without
floating point. Integer bisection encloses all fractional powers. No check
here proves a statement about a limit or over all groups.
"""
from fractions import Fraction as F
from itertools import product
from random import Random

G = list(product(range(4), repeat=2))
N = len(G)
zero = G[0]


def check(ok, why):
    if not ok:
        raise AssertionError(why)


def add(x, y):
    return (x[0]+y[0]) % 4, (x[1]+y[1]) % 4


def convolution(a, b):
    out = {}
    for x, u in a.items():
        for y, v in b.items():
            z = add(x, y)
            out[z] = out.get(z, 0)+u*v
    return out


def signed(a, sign):
    return {((i*sign) % 4, (j*sign) % 4): z for (i, j), z in a.items()}


def convolution_power(a, r):
    out = {zero: 1}
    for _ in range(r):
        out = convolution(out, a)
    return out


def fourier_abs2(a):
    out = []
    for x, y in G:
        v = [0]*4
        for (i, j), w in a.items():
            v[(x*i+y*j) % 4] += w
        out.append((v[0]-v[2])**2+(v[1]-v[3])**2)
    return out


def norm2(a):
    return sum(v*v for v in a.values())


def enclose(x, a, b):
    """Lower and upper dyadic bounds for x^(a/b) by integer comparison."""
    scale = 1 << 80
    num, den = F(x).as_integer_ratio()
    target, divisor = scale**b*num**a, den**a
    lo, hi = 0, 1 << ((target.bit_length()+b-1)//b)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if divisor*mid**b <= target:
            lo = mid
        else:
            hi = mid
    if divisor*lo**b == target:
        hi = lo
    check(divisor*lo**b <= target <= divisor*hi**b, "root interval")
    return F(lo, scale), F(hi, scale)


def compare_subquadratic(R, h, b0, r, m, s):
    scale = F(s**r, N)
    Vlo = sum(enclose(v, 2*r+1, r+1)[0] for v in R.values()) / s**r
    Ihi = scale*sum(enclose(z, 2*r+1, 2)[1] for z in h)
    Jhi = scale*sum(enclose(z, 2*r+1, 4)[1] for z in b0)
    # Compare with Q=V^(1+1/r). The second coefficient is m^(3r-1/2).
    check(Ihi**r <= Vlo**(r+1), "Hausdorff-Young")
    check(Jhi**(2*r) <= m**((6*r-1)*r)*Vlo**(2*r+2), "weighted part estimate")


def families(A, m, rng):
    # Superpose two independently partitioned copies; duplicate parts are
    # treated as separate labels. Some have mass exactly m^(-2).
    s = len(A)
    groups = []
    for weight in (F(1, 3), F(2, 3)):
        X = list(A)
        rng.shuffle(X)
        while X:
            lo, hi = (s+m*m-1)//(m*m), s//m
            if len(X) < lo:
                break
            take = rng.randint(lo, min(hi, len(X)))
            groups.append((weight, {x: F(1, s) for x in X[:take]}))
            X = X[take:]
    check(all(sum(t*nu.get(x, 0) for t, nu in groups) <= F(1, s) for x in A),
          "first packing")
    return groups


def experiment(r, m, seed):
    rng = Random(seed)
    A = rng.sample(G, 8)
    s, scale = len(A), F(len(A)**r, N)
    mu = {x: F(1, s) for x in A}
    h = fourier_abs2(mu)
    R = convolution_power(dict.fromkeys(A, 1), r)
    rho = convolution_power(mu, r-1)
    a0, b0 = [F(0)]*N, [F(0)]*N
    Pi, collision, upper, cells = F(), F(), F(), 0
    all_signs = list(product((-1, 1), repeat=3))
    for t, nu in families(A, m, rng):
        w = sum(nu.values())
        check(F(1, m*m) <= w <= F(1, m), "mass range")
        for i, z in enumerate(fourier_abs2(nu)):
            a0[i] += t*z
            b0[i] += t*z*z/w**2
        base = convolution(nu, nu)
        full = convolution(base, rho)
        upper += t*s**r*norm2(full)/w**2
        # The joint grouping of the other r-1 summands changes with the row.
        parts = []
        for v in (F(1, 4), F(3, 4)):
            blocks = [dict() for _ in range(3)]
            for z, mass in sorted(rho.items()):
                blocks[rng.randrange(3)][z] = mass
            parts.extend((v, b) for b in blocks if b)
        check(all(sum(v*b.get(z, 0) for v, b in parts) <= rho[z] for z in rho),
              "second packing")
        for v, part in parts:
            u = sum(part.values())
            signs = all_signs[cells % 8]
            g = convolution(convolution(signed(nu, signs[0]), signed(nu, signs[1])),
                            signed(part, signs[2]))
            D = rng.sample(sorted(g), max(1, len(g)//2))
            gamma = sum(g[x] for x in D)/(w*w*u)
            score = (w*u*gamma)**2/len(D)
            check(0 <= gamma <= 1 and score*w*w <= norm2(g), "cell Cauchy")
            check(norm2(g) == norm2(convolution(base, part)), "signed collision")
            Pi += t*v*s**r*score
            collision += t*v*s**r*norm2(g)/w**2
            cells += 1
    check(all(0 <= b <= a <= F(1, m) for a, b in zip(a0, b0)), "pointwise")
    chain = [scale*sum(b**l*y**(r-l) for b, y in zip(b0, h)) for l in range(r+1)]
    check(Pi <= collision <= upper == chain[1], "linear coefficients")
    check(all(x >= y for x, y in zip(chain, chain[1:])), "Fourier replacement")
    check(chain[0] == F(norm2(R), s**r), "Parseval")
    compare_subquadratic(R, h, b0, r, m, s)
    return cells, any(a > y for a, y in zip(a0, h))


def check_jumps():
    # L is piecewise constant. Integrate Phi exactly across its breakpoints.
    cuts = (0, 2, 7, 8, 19, 32)
    values = (1, 3, 17, 19, 4096)

    def phi(t):
        val = deriv = F()
        for left, right, L in zip(cuts, cuts[1:], values):
            length = max(0, min(t, right)-left)
            val += F(length*(2*(t-left)-length), 2*L)
            deriv += F(length, L)
        return val, deriv

    pairs = 0
    for x, y in product(range(33), repeat=2):
        f, d = phi(x)
        check(0 <= phi(y)[0]-f-(y-x)*d <= phi(abs(y-x))[0], "Taylor with jumps")
        if y >= x > 0:
            check(phi(y)[0]*x*x <= f*y*y, "scaling")
        pairs += 1
    print("discontinuous penalty | ordered endpoints", pairs)


if __name__ == "__main__":
    for order in (2, 3, 4, 5):
        rows = [experiment(order, m, 1192000+100*order+10*m+i)
                for m in (2, 4) for i in range(10)]
        check(any(bad for _, bad in rows), "test must witness failure of pointwise domination")
        print("r", order, "| families", len(rows), "| signed cells", sum(n for n, _ in rows),
              "| families with a_0 > h somewhere", sum(bad for _, bad in rows))
    check_jumps()
    print("PASS predictions")

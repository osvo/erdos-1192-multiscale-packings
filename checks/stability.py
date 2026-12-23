"""Finite tests for the signed cubic near-covering supplement.

Counts come from actual translates of the difference set, independently of
the algebraic intersection proof. Uses the Python 3.10+ standard library.
"""
from collections import Counter, defaultdict
from itertools import product
from random import Random


def check(ok, msg):
    if not ok:
        raise AssertionError(msg)


class Field:
    """Prime fields and F_49 = F_7[i] with i^2 = -1, encoded by a+7b."""
    def __init__(self, q):
        self.q = q
        p = 7 if q == 49 else q
        check(all(p % x for x in range(2, p)), "bad characteristic")
        F = range(q)

        def op(x, y, which):
            a, b, c, d = x % p, x//p, y % p, y//p
            if which == 0:
                return (a+c) % p+p*((b+d) % p)
            if which == 1:
                return (a-c) % p+p*((b-d) % p)
            return (a*c-b*d) % p+p*((a*d+b*c) % p)
        self.plus, self.minus, self.times = [
            [[op(x, y, k) for y in F] for x in F] for k in range(3)]
        self.inv = [None]+[self.times[x].index(1) for x in range(1, q)]
        self.chi = [0 if x == 0 else -1 for x in F]
        for x in range(1, q):
            self.chi[self.times[x][x]] = 1

    def curve(self, t):
        m = self.times
        return t, m[t][t], m[m[t][t]][t]

    def sub(self, x, y):
        m = self.minus
        return m[x[0]][y[0]], m[x[1]][y[1]], m[x[2]][y[2]]

    def add(self, x, y):
        a = self.plus
        return a[x[0]][y[0]], a[x[1]][y[1]], a[x[2]][y[2]]


def difference_set(f):
    C = [f.curve(t) for t in range(f.q)]
    D = {f.sub(x, y) for x in C for y in C if x != y}
    check(len({d[:2] for d in D}) == len(D) == f.q*(f.q-1), "graph")
    return C, D


def good(h, D):
    return h[:2] != (0, 0) and h not in D


def count_by_character(f, shift):
    a, b, d = shift
    if a == 0:
        return f.q-1
    m, s, inv, chi, add = f.times, f.minus, f.inv, f.chi, f.plus
    v = m[b][inv[a]]
    eta = m[inv[3]][s[s[m[4][m[d][inv[a]]]][m[a][a]]][m[3][m[v][v]]]]
    check(eta != 0, "shift assumed outside D")
    total = 0
    for w in range(f.q):
        value = m[add[m[a][a]][m[4][w]]][m[w][s[w][eta]]]
        total += chi[value]
    check(total*total <= 4*f.q, "cubic character estimate")
    return f.q-3+total


def intersections(f, D, rng):
    q = f.q
    if q <= 13:
        shifts = [h for h in product(range(q), repeat=3) if good(h, D)]
    else:
        # Include the line case, the double root, and typical quartics.
        shifts = [(0, 1, 0), (1, 0, f.inv[16 % (7 if q == 49 else q)])]
        for _ in range(64):
            h = tuple(rng.randrange(q) for _ in range(3))
            if good(h, D):
                shifts.append(h)
    lo, hi, triple = 2*q, 0, 0
    for h in shifts:
        pts = [x for x in D if f.sub(x, h) in D]
        check(len(pts) == count_by_character(f, h), "two translate count")
        lo, hi = min(lo, len(pts)), max(hi, len(pts))
        # Enumerate all possible third centers hitting the intersection.
        counts = Counter(f.sub(x, y) for x in pts for y in D)
        counts.pop((0, 0, 0), None)
        counts.pop(h, None)
        triple = max(triple, max(counts.values(), default=0))
    check(triple <= 4 and hi <= 2*q, "intersection upper bound")
    if q >= 49:
        check(2*lo >= q, "large field lower bound")
    print("q", q, "| good shifts", len(shifts), "| pair range", lo, hi,
          "| largest triple", triple)


def test_centers(f, D, E):
    q = f.q
    check(len(set(E)) == q, "cardinality")
    M = max(Counter(x[:2] for x in E).values())
    G0 = sum(good(f.sub(x, y), D) for x in E for y in E)
    counts = Counter(f.add(e, x) for e in E for x in D)
    S = sum(v-1 for v in counts.values())
    H = q**3-len(set(counts).union(E))
    check(H >= q*q-q+S, "counting excess")
    delta = q-M
    slack = q*q-q+delta*(q*q-q+1)-H
    check(0 <= slack <= delta*(q+2*q*delta), "near-extremizer coefficient")
    if q >= 49:
        check(40*S >= q*G0, "good pairs")
        check(2560*S >= (q-M)*q*q, "stability")
    return H, S, G0, M


def test_selection(f, C, D, E):
    """Independently enumerate selected pairs at every point in a mixed sum."""
    q, n = f.q, len(E)
    check(len(set(E)) == n, "repeated centers")
    residual = set(E)
    parts = []
    while residual:
        bins = defaultdict(list)
        for e in sorted(residual):
            for t in C:
                bins[1, f.sub(e, t)].append((e, t))
                bins[-1, f.add(e, t)].append((e, t))
        (sign, center), chosen = max(bins.items(), key=lambda kv: len(kv[1]))
        if len(chosen)**2 < q:
            break
        parts.append((sign, center, chosen))
        residual.difference_update(e for e, _ in chosen)
    deg = [sum(f.sub(x, y) in D for y in residual) for x in residual]
    check(sum(d*(d-1)*(d-2) for d in deg) <= 2*q*sum(deg)+4*n**3,
          "ordered neighbor triples")
    G = sum(good(f.sub(x, y), D) for x in E for y in E)
    P = sum(len(K)*(len(K)-1) for _, _, K in parts)
    T = n*n-sum(m*m for m in Counter(x[:2] for x in E).values())
    check(0 <= T-G-P-sum(deg) <= 4*n*len(parts), "edges between parts")
    hits = defaultdict(list)
    for e in E:
        for d in D:
            hits[f.add(e, d)].append(e)
    selected = Counter()
    for z, X in hits.items():
        for j, x in enumerate(X):
            for i in range(j):
                if good(f.sub(x, X[i]), D):
                    selected[z] += 2
    A1 = sum(selected.values())
    B1 = sum(len(hits[z])*v for z, v in selected.items())
    check((A1-(q-3)*G)**2 <= 4*q*G*G, "aggregate pair count")
    check(B1 <= 2*A1+4*(n-2)*G, "good triple count")
    for sign, center, K in parts:
        move = f.add if sign == 1 else f.sub
        for j, (a, u) in enumerate(K):
            for b, v in K[:j]:
                for w in C:
                    if w == u or w == v:
                        continue
                    z = move(center, f.sub(f.add(u, v), w))
                    check(a in hits[z] and b in hits[z], "invalid signed swap")
                    selected[z] += 2
    A = sum(selected.values())
    B = sum(len(hits[z])*v for z, v in selected.items())
    check(A-A1 == (q-2)*P, "signed pairs")
    check(B-B1 <= (2*q+2*n)*P+2*n*q*len(parts), "exceptional choices")
    check(all(v <= len(hits[z])*(len(hits[z])-1) for z, v in selected.items()),
          "overlapping selected pairs")
    S = n*q*(q-1)-len(hits)
    check(S*(2*q+4*n)**2 >= 2*A*q*(2*q+4*n)-B*q*q, "excess via tangent line")
    holes = q**3-len(set(hits).union(E))
    check(holes >= q**3-n*(q*q-q+1)+S, "adding zero")
    print("  selection | n", n, "| G", G, "| P", P, "| residual edges", sum(deg),
          "| A", A, "| B", B, "| holes", holes)


def families(q):
    rng = Random(20261223+q)
    f = Field(q)
    C, D = difference_set(f)
    intersections(f, D, rng)
    line = [(0, 0, t) for t in range(q)]
    E = rng.sample(range(q**3), q)
    random_points = [(v % q, v//q % q, v//(q*q)) for v in E]
    for label, X in [("line", line), ("curve", C), ("column+curve", line[:q//2]+C[q//2:]),
                     ("one off", line[:-1]+[C[1]]), ("random", random_points)]:
        H, S, G0, M = test_centers(f, D, X)
        if label == "line":
            check((H, S, G0, M) == (q*q-q, 0, 0, q), "vertical extremizer")
        if label == "curve":
            check(S >= q*(q-1)*(q-2)//2, "two centers for each signed triple")
        if q >= 49:
            print("  ", label, "| holes", H, "| excess", S, "| good pairs G0", G0, "| M", M)
    for delta in range(1, min(6, q)):
        # Points on the plane of the old line, and points from other planes.
        for dx in (0, 1):
            X = line[delta:]+[(dx, 1, j) for j in range(delta)]
            test_centers(f, D, X)
    if q == 5:
        values = Counter()
        for zz in product(range(q), repeat=q):
            E = [(x, y, zz[x]) for x, y, _ in C]
            values[test_centers(f, D, E)[0]] += 1
        check(sum(values.values()) == q**q, "exhaustive enumeration")
        print("  exhaustive third coordinates", q**q, "| holes range", min(values), max(values))
    if q in (13, 49, 53):
        size = 6*q//5
        # One positive and one negative component, then scattered centers.
        pts = list(C[:q//2]) + [f.sub((1, 2, 3), c) for c in C[:q//3]]
        extra = rng.sample(range(q**3), 2*size)
        pts.extend((v % q, v//q % q, v//(q*q)) for v in extra)
        test_selection(f, C, D, list(dict.fromkeys(pts))[:size])
        test_selection(f, C, D, random_points[:4*q//5])


if __name__ == "__main__":
    for field_size in (5, 7, 11, 13, 49, 53):
        families(field_size)
    print("PASS stability")

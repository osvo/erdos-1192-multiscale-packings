"""Finite obstruction certificates for one proposed order-three construction.

Use only integer arithmetic. A nullspace test certifies necessity on the
listed samples over one prime. A positive dimension would require a symbolic
identity and an independent energy proof. No unrestricted claim is tested.
"""
from random import Random


def powers(x, y, d, p):
    return [pow(x, j, p)*pow(y, d-j, p) % p for j in range(d+1)]


def derivative_free_row(case, d, p, base, t):
    # Three surfaces send P to its signed first and second moments, together
    # with (u, uP+g_i(P), alpha_i*u+f_i(P)). The row below is the nonlinear
    # offset after eliminating the auxiliary scalars u from these outputs.
    Z, W, V = base
    a, b = W
    c, e = V
    det = (a*e-b*c) % p
    inv = pow(det, -1, p)
    if case == "sum_zero":
        # weights (1,1,-2). L(W)=0 and L(V)=1.
        L = (-b*inv % p, a*inv % p)
        pairs = [(pow(2,-1,p)+t-t*t, 1-2*t),
                 (pow(2,-1,p)-t-t*t, -1-2*t), (-t*t,-2*t)]
        multiplier = 1
    elif case == "split":
        # weights (1,1,-1). L(W)=1 and L(V)=0.
        L = (e*inv % p, -c*inv % p)
        pairs = [(t,0),(0,pow(t,-1,p)),(t,pow(t,-1,p))]
        multiplier = t
    else:
        raise ValueError(case)
    points = [((Z[0]+x*a+y*c) % p, (Z[1]+x*b+y*e) % p) for x,y in pairs]
    row = []
    for x,y in points:
        row.extend(multiplier*z % p for z in powers(x,y,d,p))
    for x,y in points:
        block = powers(x,y,d+1,p)
        for l in L:
            row.extend(-l*z % p for z in block)
    return row


def insert(basis, row, p):
    for j, x in enumerate(row):
        if not x:
            continue
        if j not in basis:
            k = pow(x,-1,p)
            basis[j] = [z*k % p for z in row]
            return
        b = basis[j]
        for i in range(j,len(row)):
            row[i] = (row[i]-x*b[i]) % p


def pivot_test(case, d, p=1009):
    # These ranks refer to the sampled matrices over the indicated fields.
    rng = Random(1192+d+p)
    n0 = 3*(d+1)
    n = n0+6*(d+2)
    basis = {}
    for _ in range(n*3):
        while True:
            Z,W,V = [tuple(rng.randrange(p) for j in range(2)) for _ in range(3)]
            if (W[0]*V[1]-W[1]*V[0]) % p:
                break
        t = rng.randrange(1,p-2)
        X,Y,U = [derivative_free_row(case,d,p,(Z,W,V),z) for z in (t,t+1,t+2)]
        insert(basis,[(x-2*y+u) % p for x,y,u in zip(X,Y,U)],p)
    # Recover a basis for the exact nullspace of the sampled linear equations.
    blocks = [{} for _ in range(3)]
    for free in range(n):
        if free in basis:
            continue
        vec = [0]*n
        vec[free] = 1
        for j in sorted(basis,reverse=True):
            vec[j] = -sum(u*w for u,w in zip(vec,basis[j])) % p
        assert all(sum(u*w for u,w in zip(vec,row))%p==0 for row in basis.values())
        for i in range(3):
            insert(blocks[i],vec[i*(d+1):(i+1)*(d+1)],p)
    return n, len(basis), tuple(len(x) for x in blocks)


if __name__=='__main__':
    for prime in (1009,1013):
        for case in ("sum_zero","split"):
            for d in range(3,11):
                n,rank,dims = pivot_test(case,d,prime)
                assert rank == n and dims == (0,0,0)
                print("p",prime,case,"degree",d,"width",n,"rank",rank,
                      "nullity",n-rank,"projection dimensions",dims)
    print("PASS: 32 sampled systems of full column rank")

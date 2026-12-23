"""Finite tests for order three. Counts are integers, including repeated inputs."""
from collections import Counter
from itertools import product
import argparse

def hist(p, A, B, C):
    h = Counter()
    for x,y,z in product(A,B,C):
        h[((x[0]+y[0]+z[0])%p, (x[1]+y[1]+z[1])%p, (x[2]+y[2]+z[2])%p)] += 1
    assert sum(h.values()) == len(A)*len(B)*len(C)
    return h

def curve(p, b, c, d=0):
    return [(i, b*i*i%p, (c*i**3+d*i**2)%p) for i in range(p)]

def measure(p):
    C = curve(p,1,1)
    D = curve(p,-1,1)
    E = curve(p,1,2,1)
    h0 = hist(p,C,C,C)
    assert len(h0)==p*(p+1)*(p+2)//6
    for label, X,Y,Z in [('plain',C,C,C),('signed',C,C,D),('sheared',C,D,E)]:
        h = hist(p,X,Y,Z)
        e = sum(z*z for z in h.values())
        assert e*len(h)>=p**6
        print(p,label,p**3,len(h),e,max(h.values()))

if __name__ == '__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('primes',nargs='*',type=int,default=[5,7,11,17,23,31,43,59,73])
    print('p model targets covered mixed_energy peak')
    for p in parser.parse_args().primes:
        assert p>=5 and all(p%j for j in range(2,p))
        measure(p)

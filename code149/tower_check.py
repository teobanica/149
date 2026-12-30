#!/usr/bin/env python3
"""Exact cyclotomic support checks for higher digit constructions.

The calculations use integer coefficients in the cyclic group algebra.
A polynomial of degree below p**a vanishes at a primitive p**a root iff
its coefficients are constant in each class modulo p**(a-1). The tests
check support and the attained dimensions, not their optimality.
"""
from itertools import product

def run(p, a, r, phased):
    b = p**a
    n = b*p**r
    ts = list(product(range(p), repeat=r))
    labels = [(v,y) for v in range(b) for y in ts]
    digits = [[(v//(p**j))%p for j in range(a)] for v in range(b)]
    parent = list(range(n*n))

    def find(j):
        while parent[j] != j:
            parent[j] = parent[parent[j]]
            j = parent[j]
        return j

    def dot(x,y):
        return sum(a0*b0 for a0,b0 in zip(x,y))

    def geosum_zero(c):
        counts = [0]*b
        for u in range(p):
            counts[(u*c)%b] += 1
        return counts[:b-b//p] == counts[b//p:]

    vanished = [geosum_zero(i) for i in range(b)]
    edges = 0
    for i,(ic,ix) in enumerate(labels):
        for k,(kc,kx) in enumerate(labels):
            diff = (kc-(ic if phased else 0))%b
            mod = p
            while mod < b and diff%mod == 0:
                mod *= p
            for l,(lc,lx) in enumerate(labels):
                # Evaluate the elementary factor directly.
                hist = [0]*p
                for y in ts:
                    hist[(dot(y,lx)-dot(y,kx))%p] += 1
                nz = max(hist)!=min(hist)
                # Compute each cyclic factor in the unreduced product.
                for j in range(a):
                    s = a-1-j
                    c = (ic%(p**s)) if phased else 0
                    exponent = p**j*(c-kc)+b//p*digits[lc][s]
                    if vanished[exponent%b]:
                        nz = False
                        break
                expected = (kx == lx and (lc-kc)%mod == 0)
                if nz != expected:
                    raise ArithmeticError((p,a,r,phased,i,k,l))
                if nz:
                    edges += 1
                    parent[find(i*n+l)] = find(k*n+i)
    components = {find(x) for x in range(n*n)}
    frozen = {find(i) for i in range(n)} | {find(i*n) for i in range(n)}
    got = (len(components),len(components-frozen))
    if phased:
        R = p**r
        s = (n*(R+1)+p*R*R*(b-1))//2
        want = (s,s-R*(1+a*(p-1)))
    else:
        z = p**r*(1+a*(p-1))
        want = (z*(z+1)//2,z*(z-1)//2)
    if got != want: raise ArithmeticError((got,want))
    print(f'p={p} a={a} r={r} phased={phased!s:5} support={edges} dimensions={got}')

if __name__ == '__main__':
    for p,a,r in [(2,3,0),(2,4,0),(2,5,0),(2,3,1),(3,3,0),(3,2,1),(5,2,0)]:
        run(p,a,r,False)
        run(p,a,r,True)

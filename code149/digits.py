#!/usr/bin/env python3
"""Exact support computations for the two digit constructions.

Python 3.9+, standard library, no inputs or external data.
The sums forming Z P W are computed before cancellation by orthogonality.
A length-p^2 coefficient vector represents zero at a primitive p^2-th
root precisely if the p coefficients in each residue class modulo p
are equal, by the cyclotomic polynomial. The routine computes the number
of connected components and the number avoiding both axes. It checks
the constructions, not the optimality proofs.
"""
from itertools import product

def dimensions(p, r, with_phases):
    tails = list(product(range(p),repeat=r))
    # Both labels use the same storage order: G=(low+p*high,tail)
    # corresponds to H=(high,low,tail).
    labels = list(product(range(p),range(p),tails))
    n = len(labels)
    sq = p*p
    parent = list(range(n*n))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def join(i,j):
        i, j = find(i), find(j)
        if i != j:
            parent[i] = j

    def dot(a,b):
        return sum(x*y for x,y in zip(a,b))

    # Exponents in alpha(k,(-u-pv,-y)) and beta((u,v,y),t).
    left = [[(-(k0+p*k1)*(u+p*v)-p*dot(w,y))%sq
             for v,u,y in labels] for k0,k1,w in labels]
    right = [[p*(t1*u+t2*v+dot(yy,y))%sq
              for v,u,y in labels] for t2,t1,yy in labels]
    nz = 0
    for i, (i0,_,_) in enumerate(labels):
        phases = [(i0*u if with_phases else 0) for _,u,_ in labels]
        for k,(k0,k1,w) in enumerate(labels):
            base = [x+y for x,y in zip(left[k],phases)]
            for t,(t2,t1,yy) in enumerate(labels):
                hist = [0]*sq
                for a,b in zip(base,right[t]):
                    hist[(a+b)%sq] += 1
                nonzero = hist[p:] != hist[:-p]
                expected = t2 == k0 and yy == w and (
                    k0 != (i0 if with_phases else 0) or t1 == k1)
                if nonzero != expected:
                    raise ValueError((p,r,i,k,t,hist))
                if nonzero:
                    join(i*n+t,k*n+i)
                    nz += 1
    components = {find(i) for i in range(n*n)}
    frozen = {find(i) for i in range(n)} | {find(i*n) for i in range(n)}
    actual = (len(components),len(components-frozen))
    q = n//p
    if with_phases:
        s = p*q*(q+1)//2 + p*(p-1)//2*(q//p)**2
        predicted = (s,s-q-(p-1)*(q//p))
    else:
        z = q+(n-q)//p
        predicted = (z*(z+1)//2,z*(z-1)//2)
    if actual != predicted:
        raise ValueError((p,r,with_phases,actual,predicted))
    return nz,actual

if __name__ == "__main__":
    for p,r in [(2,0),(2,1),(2,2),(3,0),(3,1),(5,0)]:
        for phased in [False,True]:
            nz,(s,s0) = dimensions(p,r,phased)
            kind = 'monomial' if phased else 'permutation'
            print(f'p={p} r={r} {kind:11s} support={nz} dimensions=({s},{s0})')

#!/usr/bin/env python3
"""Independent finite checks of the frozen-column loss comparison.

The script enumerates all centers and allowed elementary translations.
For each choice each orbit is either fully frozen or fully free. The orbit
through zero must be frozen, and the least possible remaining cost is found
by adding exactly those orbit costs which are negative. All arithmetic is
rational. These finite tests supplement the general proof.
"""
from fractions import Fraction as F
from itertools import product

def check(p,a,r):
    b = p**a
    R = p**r
    n = b*R
    z = R*(1+a*(p-1))
    tails = list(product(range(p),repeat=r))
    zero = (0,)*r
    cells = [(x,y) for x in range(b) for y in tails]
    def scale(x):
        x %= b
        if not x:
            return 1
        s = b//p
        while not x%p:
            s //= p
            x //= p
        return s
    def orbit(x,y,c,v):
        return frozenset((((x-c)*(1+p*t)+c)%b,
                tuple((j+t*k)%p for (j,k) in zip(y,v)))
                for t in range(b//p))
    def build(c,v):
        parts = set(orbit(x,y,c,v) for x,y in cells)
        weights = {}
        for x,y in cells:
            s = scale(x-c)
            weights[x,y] = F(1,p if s==1 and v!=zero else s*s)
        loss = capacity-1-sum(weights.values())
        assert loss==R*(p-1)*(v!=zero)
        return parts,weights,loss
    capacity = 1+R*(1+p-F(p,b))
    pot = {(x,y):F(int(y==zero),p*scale(x)**2) for x,y in cells}
    candidates = [build(c,v) for c in range(b)
                  for v in (tails if a>1 else [zero])]
    total = 0
    count = 0
    for i in cells:
        x,y = i
        h = scale(x)
        frozen = [(t,w) for t,w in cells if (i==(0,zero) or
                (w==zero and t%(b//h)==0) or (y==zero and scale(t)>h))]
        ref = sum(F(1,scale(t-x)**2)+pot[t,w]-pot[i]+(i==(t,w))
                  for t,w in frozen)
        total += ref
        for parts,weights,loss in candidates:
            cost = loss
            for part in parts:
                block = sum(weights[j]+pot[j]-pot[i]+(i==j) for j in part)
                if (0,zero) in part or i==(0,zero) or block<0:
                    cost += block
            if cost<ref: raise ArithmeticError((p,a,r,i,cost,ref))
            count += 1
    assert total == 2*z
    print(f'p={p} a={a} r={r}: {count} column comparisons; minimum total={total}')

if __name__=='__main__':
    for parameters in ((2,3,1),(2,4,1),(2,5,0),(3,2,1),(3,3,0),(5,2,0)):
        check(*parameters)

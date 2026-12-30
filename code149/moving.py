#!/usr/bin/env python3
"""Exact small checks of the winding and cube-root arguments. Python >=3.8."""
from itertools import product, permutations
from collections import Counter

# All phase exponents are measured in ninths of a turn. All three cube
# roots of every third root of unity are then represented exactly.
n = 3
labels = list(product(range(n), repeat=2))
def create_table(values):
    q = [[0]*3 for _ in range(3)]
    for (i,b), val in zip(product((1,2),repeat=2),values):
        q[i][b] = 3*val
    return q

def cube_lift(q,t):
    # t is an exponent of a chosen cube root of the cycle ratio.
    delta = [(t+q[i][i-1]-q[i][(i+1)%3])%9 for i in range(3)]
    assert sum(delta)%9 == 0
    v = [0,-delta[2],delta[1]]
    # i=1 gives v_2 - v_0 = delta_1. i=2 gives v_0 - v_1 = delta_2.
    u = [-v[i-1]-q[i][i-1] for i in range(3)]
    q1 = [[(q[i][j]+u[i]+v[j])%9 for j in range(3)] for i in range(3)]
    assert all(q1[i][i-1]==0 and q1[i][(i+1)%3]==t%9 for i in range(3))
    # (F_3 otimes_{q'} F_3) P has entries w^(ib+aj-2jb)*q'_{ij} where w^3=1.
    return tuple(tuple((3*(i*b+a*j-2*j*b)+q1[i][j])%9
                       for j,b in labels) for i,a in labels)

def val(terms):
    # Exact coefficient tuple in Z[x]/(x^6+x^3+1).
    counts = [0]*9
    for k in terms:
        counts[k%9]+=1
    return tuple(counts[k]-counts[k%3+6] for k in range(6))

def product_entry(A,B,r,c):
    return val(A[r][i]+B[i][c] for i in range(9))

def main():
    matrices = set()
    for tau in permutations(range(3)):
        for values in product(range(3),repeat=4):
            original = create_table(values)
            q = [[row[j] for j in tau] for row in original]
            L = [q[i][(i+1)%3]-q[(i+1)%3][i] for i in range(3)]
            a = [sum(row) for row in q]
            c = [sum(row) for row in zip(*q)]
            assert c[0]-a[0]-c[1]+a[1] == sum(L)-3*L[0]
            assert sum(L)%3==0
            for t in range(sum(L)//3,sum(L)//3+9,3):
                matrices.add(cube_lift(q,t))
    print('6 matchings x 81 tables x 3 roots = 1458 lifts')
    print('Distinct matrices:',len(matrices))
    # Bilinearity reduces all pairwise products to a matrix spanning set
    # obtained directly by grouping the five independent entry supports.
    def block(i,j):
        return i if i==j else 3+(j-i)%3
    blocks = sorted(set(block(i,j) for i,j in labels))
    assert len(blocks)==5
    def base(u,v):
        (i,a),(j,b)=labels[u],labels[v]
        return 3*(i*b+a*j-2*j*b)
    for x,y in product(blocks,repeat=2):
        for u,v in product(range(9),repeat=2):
            def entry(r,s):
                return val(base(u,k)+base(k,v) for k in range(9)
                           if block(labels[u][0],labels[k][0])==r and
                           block(labels[k][0],labels[v][0])==s)
            assert entry(x,y)==entry(y,x)
    print('All 25 ordered support products commute exactly.')
    # Check that for every relabelling, the full dephased torus
    # violates the integral winding constraint for some coordinate.
    hist = Counter()
    for columns in permutations(range(9)):
        groups=[i%3 for i in columns]
        ok=0
        for i,b in product((1,2),repeat=2):
            if all((labels[u][0]==i)==(groups[u]==b) for u in range(9)):
                ok+=1
        hist[ok]+=1
    print('Number of admissible single-coordinate loops (out of four) -> multiplicity:', sorted(hist.items()))
    assert sum(hist.values())==362880 and max(hist)==2
    print('All checks passed.')
if __name__=='__main__':
    main()

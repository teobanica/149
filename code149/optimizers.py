"""Count all optimizing permutations and recover the two order-16 phase tables."""
from collections import Counter
from itertools import permutations, product
from math import gcd, lcm, factorial
from placements import vanishes


def components(size, edges):
    """Undirected connectivity, using arrays of parent pointers."""
    parent = list(range(size))

    def root(a):
        while parent[a] != a:
            a = parent[a]
        return a

    for a, b in edges:
        parent[root(a)] = root(b)
    return [root(i) for i in range(size)]


def local_support(m, n, images):
    """Support (i*n+b,t) in source block k of (F_m x I) P (I x F_n)."""
    blocks = {}
    for a, image in enumerate(images):
        j, b = divmod(image, n)
        blocks.setdefault(b, []).append((j, a))
    L = lcm(m, n)
    for b, pairs in blocks.items():
        for i, t in product(range(m), range(n)):
            powers = (i*j*(L//m) + a*t*(L//n) for j, a in pairs)
            if not vanishes(L, powers):
                yield i*n+b, t


def count(m, n):
    N = m*n
    # Cache the support of each source block. Group equal supports while
    # enumerating every labelled permutation, retaining multiplicities.
    blocks = {b: tuple(local_support(m, n, b)) for b in permutations(range(N), n)}
    types = Counter(tuple(blocks[P[i:i+n]] for i in range(0, N, n))
                    for P in permutations(range(N)))
    assert sum(types.values()) == factorial(N)
    d = gcd(m, n)
    raw, free = d*(d+1)//2, d*(d-1)//2
    nr = nf = 0
    for pattern, multiplicity in types.items():
        edges = ((x, k*n+t) for k, row in enumerate(pattern) for x, t in row)
        labels = components(N, edges)
        active = set(labels)
        frozen = set(labels[:n]) | set(labels[::n])
        assert len(active) <= raw and len(active-frozen) <= free
        if len(active) == raw:
            nr += multiplicity
        if len(active-frozen) == free:
            nf += multiplicity
    L = N//(d*d)
    F = factorial(L)*d**L
    phi = sum(gcd(i, d) == 1 for i in range(d))
    assert nr == phi*F**d
    assert nf == phi*factorial(d*L)*F**(d-1)
    print(m, n, factorial(N), nr, nf)


def order_sixteen(eps):
    # Table columns and input frequency labels are ordered as tau(t).
    # In block i, P sends (i,u) to (-u0-2*u1,tau(i)), up to its phase.
    def edges():
        for i, j, t in product(range(4), repeat=3):
            t1, t0 = divmod(t, 2)
            powers = (eps*(i % 2)*u0 - j*(u0+2*u1) + 2*(u0*t1+u1*t0)
                      for u0, u1 in product(range(2), repeat=2))
            if not vanishes(4, powers):
                yield 4*j+i, 4*i+t

    labels = components(16, edges())
    alphabet = {}
    result = ''.join(alphabet.setdefault(c, chr(97+len(alphabet))) for c in labels)
    rows = tuple(result[i:i+4] for i in range(0, 16, 4))
    assert rows == (('abcb', 'bded', 'cefe', 'bded'),
                    ('abcb', 'bdbe', 'cbfb', 'bebg'))[eps], rows
    frozen = set(result[:4]) | set(result[::4])
    assert frozen == set('abc')
    print('epsilon', eps, *rows, 'dimensions', len(alphabet), len(alphabet)-len(frozen))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    print('m n permutations optimal_unrestricted optimal_dephased')
    for m, n in [(2, 2), (2, 3), (2, 4), (3, 3)]:
        count(m, n)
    for eps in (0, 1):
        order_sixteen(eps)

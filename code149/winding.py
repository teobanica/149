"""Enumerate the image of the winding obstruction for small factor orders.

A row block has n labels and a column block has m. Their intersection
counts have row sums n and column sums m. Repeated edges have the same
residue. The index is the image size after subtracting one edge residue.
"""
from itertools import permutations, product
from math import gcd, lcm


def graphs(m, n):
    """Enumerate all support graphs of the integral intersection tables."""
    rows = [r for r in product(range(m+1), repeat=n) if sum(r) == n]
    def fill(i, left, edges):
        if i == m:
            assert not any(left)
            yield edges
            return
        for row in rows:
            if all(x <= y for x, y in zip(row, left)):
                tail = tuple(y-x for x, y in zip(row, left))
                active = tuple((i, b) for b, x in enumerate(row) if x)
                yield from fill(i+1, tail, edges + active)
    yield from fill(0, (m,)*n, ())


def orbit(edges, m, n):
    """Relabel both axes independently, fixing each zero label."""
    for rows in permutations(range(1, m)):
        for cols in permutations(range(1, n)):
            R, C = (0,) + rows, (0,) + cols
            yield tuple(sorted((R[i], C[b]) for i, b in edges))


def component_count(edges, m, n):
    groups = list(range(m+n))
    for i, b in edges:
        u, v = groups[i], groups[m+b]
        groups = [u if x == v else x for x in groups]
    return len(set(groups))


def image_size(edges, m, n):
    """Generate the subgroup using the individual interior windings."""
    L = lcm(m, n)
    H = {(0,)*(len(edges)-1)}
    for j, t in product(range(1, m), range(1, n)):
        # a_j = c_t = 1 for the winding at (j,t), all other sums vanish.
        values = [(L//m)*(b == t) - (L//n)*(i == j) for i, b in edges]
        g = tuple((v-values[0]) % L for v in values[1:])
        if g in H:
            continue
        enlarged = H.copy()
        for k in range(1, L+1):
            offset = tuple((k*x) % L for x in g)
            if offset in H:
                break
            for h in H:
                enlarged.add(tuple((x+y) % L for x, y in zip(h, offset)))
        assert len(enlarged) == k*len(H)
        H = enlarged
    return len(H)


def check(m, n):
    tables = list(graphs(m, n))
    pending = set(tables)
    supports = len(pending)
    classes = 0
    sizes = {}
    while pending:
        E = pending.pop()
        pending.difference_update(orbit(E, m, n))
        classes += 1
        k = component_count(E, m, n)
        index = image_size(E, m, n)
        assert index*gcd(m, n)**k == n**(m-1)*m**(n-1)
        sizes[k] = index
    print(m, n, len(tables), supports, classes, sorted(sizes.items()))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    print('m n tables graphs orbits (components, winding index)')
    for m, n in product(range(2, 5), repeat=2):
        check(m, n)

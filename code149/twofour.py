"""Exact support of a commuting placement for Z4^2 against the binary group."""
from itertools import product


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def cyclic(t):
    return tuple(x + 2*y for x, y in zip(t[:2], t[2:]))


def walsh(i, g):
    x, y = g[:2], g[2:]
    v = (0, 1) if i[:2] == (1, 0) else (1, 0)
    return tuple((s + t*x[0]*x[1]) % 2 for s, t in zip(y, v)) + x


labels = list(product(range(2), repeat=4))
placement = {(i, walsh(i, g)): (tuple(-a % 4 for a in cyclic(g)), i)
             for i in labels for g in labels}
assert len(placement) == len(set(placement.values())) == 256
parent = {cell: cell for cell in product(labels, repeat=2)}


def root(t):
    while parent[t] != t:
        parent[t] = parent[parent[t]]
        t = parent[t]
    return t


for i, k, l in product(labels, repeat=3):
    hist = [0]*4
    for w in labels:
        u, j = placement[i, w]
        assert j == i
        hist[(dot(cyclic(k), u) + 2*dot(l, w)) % 4] += 1
    # The integer real and imaginary parts must vanish separately.
    if hist[0] != hist[2] or hist[1] != hist[3]:
        parent[root((i, l))] = root((k, i))
components = {root(c) for c in parent}
frozen = {root(c) for c in parent if labels[0] in c}
dims = len(components), len(components - frozen)
assert dims == (46, 37)
print("Z4^2 versus F2^4: unrestricted %d, dephased %d" % dims)

"""Direct formal matrix products in orders 4, 9 and 16."""
from collections import defaultdict
from itertools import product
from placements import remainder


def order_four():
    """The original four-by-four family and its row-2 column-2 commutator."""
    def matrix(q):
        return [(1, 1, 1, 1), (1, -1, 1, -1),
                (1, q, -1, -q), (1, -q, -1, q)]

    def entry(q, r):
        return sum(matrix(q)[1][j] * matrix(r)[j][1] for j in range(4))

    # The commutator is multi-affine, so this grid tests a polynomial identity.
    for q, r in product((1, -1), repeat=2):
        assert entry(q, r) - entry(r, q) == 2*(r-q)
        h = matrix(q)
        for i, a, j, b in product(range(2), repeat=4):
            assert h[2*i+a][2*j+b] == (-1)**(i*j+a*b) * q**(i*b)
    print("order 4 before the swap, commutator entry (2,2) = 2(r-q)")


def verify(m, sign):
    # The right permutation sends (k,b) to (sign*b,k).
    # At sign -1 take symmetric Q, at sign +1 quarter-turn invariant Q.
    indices = list(product(range(m), repeat=2))

    def cell(i, k):
        if sign == -1:
            return tuple(sorted((i, k)))
        return min((i, k), (k, -i % m), (-i % m, -k % m), (-k % m, i))

    def exponent(x, y):
        i, a = x
        k, b = y
        return sign*i*b + a*k

    # Each key below is a formal Laurent monomial in independent phases.
    # A list of exponents stores a sum of powers of the primitive m-th root.
    for x, y in product(indices, repeat=2):
        i, _ = x
        j, _ = y
        gram = defaultdict(list)
        qr = defaultdict(list)
        rq = defaultdict(list)
        target = defaultdict(list)
        for z in indices:
            k, _ = z
            u, v = cell(i, k), cell(k, j)
            ratio = () if u == cell(j, k) else (u, cell(j, k))
            gram[ratio].append(exponent(x, z) - exponent(y, z))
            power = exponent(x, z) + exponent(z, y)
            qr[u, v].append(power)
            rq[v, u].append(power)
            target[u, u].append(power)
        def reduce_polynomial(p):
            ans = {}
            for key, powers in p.items():
                coeff = remainder(m, powers)
                if any(coeff):
                    ans[key] = coeff
            return ans
        identity = {(): remainder(m, [0]*(m*m))} if x == y else {}
        assert reduce_polynomial(gram) == identity
        assert reduce_polynomial(qr) == reduce_polynomial(rq) == reduce_polynomial(target)
    family = "symmetric" if sign == -1 else "quarter-turn"
    print("m", m, family, "phases", len({cell(*p) for p in indices}),
          "Hadamard and H_Q H_R = H_R H_Q = H_(QR) H_1")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    order_four()
    for m in (2, 3, 4):
        for sign in (-1, 1):
            verify(m, sign)

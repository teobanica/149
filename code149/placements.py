"""Fixed right permutations of cyclic Fourier products, with independent phases."""
from itertools import permutations, product
from math import factorial, gcd, lcm

# Coefficients of Phi_r(X), in increasing degree. Arithmetic is over Z.
PHI = {2: (1, 1), 3: (1, 1, 1), 4: (1, 0, 1),
       6: (1, -1, 1), 12: (1, 0, -1, 0, 1), 18: (1, 0, 0, -1, 0, 0, 1)}


def remainder(order, powers):
    """Reduce a sum of powers of the primitive root modulo Phi_order."""
    counts = [0] * order
    for exponent in powers:
        counts[exponent % order] += 1
    phi = PHI[order]
    for j in range(order - len(phi), -1, -1):
        lead = counts[j + len(phi) - 1]
        if lead:
            for k, coefficient in enumerate(phi):
                counts[j + k] -= lead * coefficient
    return tuple(counts[:len(phi)-1])


def vanishes(order, powers):
    return not any(remainder(order, powers))


def colors(m, n, kind):
    """Cells with equal labels share a phase. Label None fixes a phase to 1."""
    d = gcd(m, n)
    table = {}
    for i, b in product(range(m), range(n)):
        if kind == "full":
            label = (i, b) if i and b else None
        elif kind == "symmetric":
            label = tuple(sorted((i, b))) if i and b else None
        elif kind == "symmetric_all":
            label = tuple(sorted((i, b)))
        elif kind == "diagonal":
            label = 1 if i and b else None
        elif kind == "rotation":
            # All quarter-turn orbits of Z_3^2, including both axes.
            assert m == n == 3
            label = int(i != 0) + int(b != 0)
        elif kind == "quotient":
            label = tuple(sorted((i % d, b % d)))
        else:
            raise ValueError(kind)
        table[i, b] = label
    return table


def compatible(m, n, labels, k, images):
    """Check all columns (k,t) of M = (F_m x I) P (I x F_n)."""
    blocks = {}
    for a, image in enumerate(images):
        j, b = divmod(image, n)
        blocks.setdefault(b, []).append((j, a))
    order = lcm(m, n)
    for b, pairs in blocks.items():
        for i, t in product(range(m), range(n)):
            if labels[i, b] != labels[k, t]:
                powers = (i*j*(order//m) + a*t*(order//n) for j, a in pairs)
                if not vanishes(order, powers):
                    return False
    return True


def count(m, n, kind):
    """Inspect all permutations, caching the criterion for each source block."""
    labels = colors(m, n, kind)
    allowed = [{block for block in permutations(range(m*n), n)
                if compatible(m, n, labels, k, block)} for k in range(m)]
    total = anchored = 0
    for perm in permutations(range(m*n)):
        for k in range(m):
            if perm[k*n:(k+1)*n] not in allowed[k]:
                break
        else:
            total += 1
            if perm[0] == 0:
                anchored += 1
    return total, anchored


def quotient(m, n):
    """Negative swap along the common cyclic quotient of order d."""
    d = gcd(m, n)
    images = []
    for i, a in product(range(m), range(n)):
        chi, a0 = divmod(a, n//d)
        j = i//d - (m//d)*chi
        b = i % d + d*a0
        images.append(n*(j % m) + b)
    assert sorted(images) == list(range(m*n))
    labels = colors(m, n, "quotient")
    assert len(set(labels.values())) == d*(d+1)//2
    for k in range(m):
        assert compatible(m, n, labels, k, images[k*n:(k+1)*n])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    print("m n family permutations commuting fixing_origin")
    for m, n, kind in [(2, 2, "full"), (2, 3, "full"), (3, 3, "full"),
                       (3, 3, "symmetric"), (3, 3, "symmetric_all"),
                       (3, 3, "diagonal"), (3, 3, "rotation")]:
        print(m, n, kind, factorial(m*n), *count(m, n, kind))
    for m, n in [(2, 4), (3, 6), (4, 6), (6, 9)]:
        quotient(m, n)
        d = gcd(m, n)
        print("quotient", m, n, "gcd", d, "independent phases", d*(d+1)//2)

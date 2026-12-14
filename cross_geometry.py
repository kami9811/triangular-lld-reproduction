"""Independent coordinate and symmetry routines for the cross-checks."""

from itertools import product

if not __debug__:
    raise RuntimeError("Python assertions must be enabled")
O = (0, 0)
D = {(1, 0), (0, 1), (1, 1), (-1, 0), (0, -1), (-1, -1)}


def plus(p, q):
    return (p[0] + q[0], p[1] + q[1])


def neg(p):
    return (-p[0], -p[1])


def shift(P, d):
    return {plus(p, d) for p in P}


def ball(n):
    P = {O}
    for _ in range(n):
        P.update(set().union(*(shift(P, d) for d in D)))
    return P


G = [(a, b) for a, b in product(D, repeat=2) if plus(a, b) in D]


def act(g, p):
    return tuple(x * p[0] + y * p[1] for x, y in zip(*g))


assert len(G) == 12

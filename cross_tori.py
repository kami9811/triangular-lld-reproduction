"""Check both fixed representatives on all HNF quotients up to index 64."""

from pathlib import Path
from math import gcd
from collections import Counter
import json
from itertools import product
from cross_geometry import O, D, plus, neg, shift, ball, G, act

ph = json.loads(Path("unrestricted-periodic-phases.json").read_text())
labels = {}
for p in ph:
    d = p["w"]
    S = {x for x, y in p["sensors"]}
    assert not any((x - 44 * y) % d == 0 for x, y in ball(3) - {O})
    for g in G:
        a, b = [x - 44 * y for x, y in g]
        for t in range(d):
            labels[bytes((a * x + b * y + t) % d in S for x, y in sorted(ball(7)))] = (
                d // gcd(a, d),
                d // gcd(b, d),
                d // gcd(a + b, d),
            )
print(Counter(labels.values()))
for m, n in product([95, 190], repeat=2):
    print(m, n, sum(m % x == n % y == 0 for x, y, z in labels.values()))


def dot(u, v):
    return sum(x * y for x, y in zip(u, v))


def minus(u, v, k):
    return tuple(x - k * y for x, y in zip(u, v))


def test(a, b, c):
    N = a * c
    u = (a, 0)
    v = (b, c)
    while True:
        if dot(u, u) > dot(v, v):
            u, v = v, u
        if 2 * abs(dot(u, v)) <= dot(u, u):
            break
        v = minus(v, u, (2 * dot(u, v) + dot(u, u)) // (2 * dot(u, u)))
    if u[0] * v[1] - u[1] * v[0] < 0:
        v = neg(v)
    F = [(v[1], -v[0]), (-u[1], u[0])]

    def rep(p):
        return minus(minus(p, u, dot(p, F[0]) // N), v, dot(p, F[1]) // N)

    V = {rep(x) for x in product(range(a), range(c))}
    assert len(V) == N
    nb = {p: {rep(plus(p, d)) for d in D} | {p} for p in V}
    # Fixed representative. Translation averaging not required for the legality test.
    for ph0 in ph:
        d = ph0["w"]
        S = {x for x, y in ph0["sensors"]}
        M = set()
        for w, f in zip([u, v], F):
            if (w[0] - 44 * w[1]) % d == 0:
                continue
            cut = {p for p in V if any(not 0 <= dot(plus(p, z), f) < N for z in D)}
            assert len(cut) <= 2 * max(abs(dot(z, f)) for z in D)
            M.update(cut)
        C = M | {(x, y) for x, y in V if (x - 44 * y) % d in S}
        for p in V - C:
            assert C & nb[p] and all(C & nb[q] != C & nb[p] for q in nb[p] - C - {p})


k = 0
for a in range(1, 65):
    for c in range(1, 65 // a + 1):
        for b in range(a):
            test(a, b, c)
            k += 1
print("HNF passed", k)
assert k == 3422

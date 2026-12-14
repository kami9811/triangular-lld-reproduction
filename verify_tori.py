"""Independent finite checks. Python 3 standard library, no writes."""

if not __debug__:
    raise RuntimeError("Python assertions must be enabled")
from collections import Counter
from itertools import product
from math import gcd
from pathlib import Path
import json

data = json.loads(
    (Path(__file__).resolve().parent / "unrestricted-periodic-phases.json").read_text()
)
D = [(1, 0), (1, 1), (0, 1), (-1, 0), (-1, -1), (0, -1)]


def add(p, q):
    return (p[0] + q[0], p[1] + q[1])


def norm(p):
    return max(abs(p[0]), abs(p[1]), abs(p[0] - p[1]))


def dot(a, p):
    return a[0] * p[0] + a[1] * p[1]


B = [p for p in product(range(-7, 8), repeat=2) if norm(p) <= 7]
# Generate D6 by mapping e1 to D[i] and e2 to D[i +/- 2].
words = {}
families = []
for f in data:
    w = f["w"]
    S = {x for x, y in f["sensors"] if y == 0}
    assert f["h"] == 1 and f["s"] == 44 and len(S) * 95 == 21 * w
    assert all({(x + i) % w for x in S} != S for i in range(1, w))
    h = (1, -44)
    assert all(dot(h, p) % w for p in B if p != (0, 0))
    for i, j in product(range(6), (-2, 2)):
        a = dot(h, D[i]), dot(h, D[(i + j) % 6])
        for t in range(w):
            key = bytes((dot(a, p) + t) % w in S for p in B)
            label = (w, tuple(w // gcd(w, dot(a, p)) for p in D[:3]))
            assert words.setdefault(key, label) == label
        families.append((w, a, S))
print(
    "labelled radius-7 words by (index, orders x,diagonal,y)", Counter(words.values())
)
assert len(words) == 1710
# Test uniqueness of one-step continuation directly from overlaps.
for e in [(1, 0), (0, 1)]:
    pairs = [(i, B.index(add(p, e))) for i, p in enumerate(B) if add(p, e) in B]
    left = Counter(bytes(z[i] for i, j in pairs) for z in words)
    right = Counter(bytes(z[j] for i, j in pairs) for z in words)
    assert left == right and max(left.values()) == 1
    print("unique overlap successors", e, len(left))
labels = Counter(words.values())
for m, n in product(range(1, 191), repeat=2):
    count = sum(c for (w, (r, _, s)), c in labels.items() if m % r == 0 and n % s == 0)
    assert count == (
        0
        if m % 95 or n % 95
        else [570, 950, 1710][int(m % 190 == 0) + int(n % 190 == 0)]
    )
print("36100 residue pairs verified")


def compatible(u):
    return {i for i, (w, a, S) in enumerate(families) if dot(a, u) % w == 0}


u, v = (5, -20), (19, -19)
assert abs(u[0] * v[1] - v[0] * u[1]) == 285
assert compatible(u) and compatible(v) and not compatible(u) & compatible(v)
print("joint obstruction at index 285", compatible(u), compatible(v))


def det(p, q):
    return p[0] * q[1] - p[1] * q[0]


def reduce_basis(u, v):
    while True:
        if dot(u, u) > dot(v, v):
            u, v = v, u
        if abs(2 * dot(u, v)) <= dot(u, u):
            break
        k = (2 * dot(u, v) + dot(u, u)) // (2 * dot(u, u))
        v = v[0] - k * u[0], v[1] - k * u[1]
    return (u, v) if det(u, v) > 0 else (u, (-v[0], -v[1]))


def test(m, n, b, rect=False):
    u, v = (m, 0), (b, n)
    if not rect:
        u, v = reduce_basis(u, v)
    N = m * n
    assert det(u, v) == N
    i = min(
        (j for j in range(len(families)) if families[j][0] == 95),
        key=lambda i: (i not in compatible(u), i not in compatible(v)),
    )
    w, a, S = families[i]
    assert w == 95
    active = [i not in compatible(p) for p in (u, v)]

    def proj(p):
        q, y = divmod(p[1], n)
        return y * m + (p[0] - q * b) % m

    P = [(x, y) for y in range(n) for x in range(m)]
    G = []
    mark = set()
    res = []
    for z, p in enumerate(P):
        c = det(p, v) // N
        d = det(u, p) // N
        res.append((dot(a, p) - c * dot(a, u) - d * dot(a, v)) % w)
        G.append({z})
        for step in D:
            q = add(p, step)
            G[z].add(proj(q))
            if (active[0] and det(q, v) // N != c) or (
                active[1] and det(u, q) // N != d
            ):
                mark.add(z)
    hist = Counter(r for z, r in enumerate(res) if z not in mark)
    t = min(range(w), key=lambda t: sum(hist[(s - t) % w] for s in S))
    C = mark | {z for z, r in enumerate(res) if (r + t) % w in S}
    I = [A & C for A in G]
    assert all(I) and all(
        I[z] != I[q] for z, A in enumerate(G) if z not in C for q in A - C - {z}
    ), (m, n, b)
    assert 0 <= 95 * len(C) - 21 * N <= 74 * len(mark)
    assert not compatible(u) & compatible(v) or not mark
    if rect:
        assert len(mark) <= 2 * (n * bool(m % 95) + m * bool(n % 95))
    else:
        assert len(mark) ** 2 * 3 <= 128 * N * N // dot(
            u if active[0] else v, u if active[0] else v
        )
    return tuple(active)


print(
    "HNF seam tests by active cuts",
    Counter(
        test(m, n, b) for m in range(1, 21) for n in range(1, 13) for b in range(m)
    ),
)
print(
    "skew, compatible and thin",
    Counter(
        test(m, n, b)
        for m, n, b in [
            (95, 1, 44),
            (190, 1, 44),
            (95, 3, 37),
            (285, 1, 14),
            (95, 37, 13),
            (500, 1, 44),
            (501, 1, 44),
            (951, 2, 88),
            (285, 1, 44),
        ]
    ),
)
print(
    "rectangle tests",
    Counter(
        test(m, n, 0, True)
        for m, n in [
            *product([1, 2, 3, 4, 7, 94, 95, 96, 190], [1, 2, 3, 4, 94, 95, 96, 190]),
            (1, 10001),
            (10001, 2),
            (95, 997),
            (997, 95),
        ]
    ),
)

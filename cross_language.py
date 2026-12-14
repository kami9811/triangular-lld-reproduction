"""Reconstruct the radius-seven language with sets of byte strings and full joins."""

import sys, json
from collections import Counter, defaultdict
from pathlib import Path
from cross_geometry import O, D, plus, neg, shift, ball, G, act


def check(w, s, S):
    assert all({(i + t) % w for i in S} != S for t in range(1, w))

    def member(p):
        return (p[0] - s * p[1]) % w in S

    def sig(p):
        return {x for x in shift(ball(1), p) if member(x)}

    counts = Counter()
    diff = Counter()
    for i in range(w):
        p = (i, 0)
        A = sig(p)
        assert A
        counts[len(A)] += 1
        for d in D:
            q = plus(p, d)
            if not member(p) and not member(q):
                assert A != sig(q)
                if d > O:
                    diff[len(A ^ sig(q))] += 1
    print("verified", w, s, counts, diff)
    out = set()
    for g in G:
        f = [(a - s * b) % w for a, b in g]
        for t in range(w):
            out.add(
                bytes((x * f[0] + y * f[1] + t) % w in S for x, y in sorted(ball(7)))
            )
    return out


A = check(
    95,
    52,
    {6, 13, 15, 23, 27, 30, 35, 39, 44, 46, 52, 55, 61, 63, 68, 72, 77, 80, 84, 92, 94},
)
ph = json.loads(Path("unrestricted-periodic-phases.json").read_text())
B, C = [check(p["w"], p["s"], {x for x, y in p["sensors"]}) for p in ph]
assert C == A and not B & A and (len(B), len(A)) == (1140, 570)


def project(P, Q, d=O):
    ids = {x: i for i, x in enumerate(sorted(P))}
    return list(ids[plus(x, d)] for x in sorted(Q))


def take(w, idx):
    return bytes(map(w.__getitem__, idx))


raw = Path(sys.argv[1]).read_bytes()
P = ball(4)
e = (1, 0)
L = P | shift(P, e)
U, V = [project(L, P, d) for d in [O, e]]
pairs = set()
for i in range(0, len(raw), 16):
    n = int.from_bytes(raw[i : i + 16], "little")
    assert n < 2**70
    w = bytes((n >> k) & 1 for k in range(70))
    pairs.add((take(w, U), take(w, V)))
assert len(pairs) == 72917
perms = [[sorted(P).index(act(g, x)) for x in sorted(P)] for g in G]
for sweep in range(1, 100):
    l, r = map(set, zip(*pairs))
    common = l & r
    allowed = {w for w in common if all(take(w, h) in common for h in perms)}
    new = {(a, b) for a, b in pairs if a in allowed and b in allowed}
    if new == pairs:
        break
    pairs = new
assert (sweep, len(pairs), len(allowed)) == (13, 1856, 1606)
print("stable", sweep, len(pairs), len(allowed))


def index(P, Q, d):
    return project(P, Q), project(P, shift(Q, neg(d)))


for r in range(4, 8):
    maps = [index(P, P & shift(P, d), d) for d in ball(2) - {O}]
    rounds = 0
    while True:
        keep = allowed.copy()
        for i, j in maps:
            keys = {take(w, j) for w in allowed}
            keep = {w for w in keep if take(w, i) in keys}
        if keep == allowed:
            break
        rounds += 1
        allowed = keep
    assert (rounds, len(allowed)) == [(0, 1606), (4, 1566), (1, 1698), (1, 1710)][r - 4]
    print("radius", r, rounds, len(allowed), flush=True)
    if r == 7:
        break
    # Join entire relations without any symmetry quotient.
    for d in sorted(D):
        Q = ball(r)
        T = shift(Q, d)
        i, j = project(P, P & T), project(Q, shift(P & T, neg(d)))
        ext = defaultdict(list)
        k = project(Q, shift(T - P, neg(d)))
        for w in keep:
            ext[take(w, j)].append(take(w, k))
        order = sorted(P) + sorted(T - P)
        P = P | T
        idx = [order.index(x) for x in sorted(P)]
        allowed = {take(a + b, idx) for a in allowed for b in ext[take(a, i)]}
    assert len(allowed) == [2416, 1746, 1782][r - 4]
    print("joined", len(allowed))
assert allowed == A | B


def successor(d):
    i, j = index(P, P & shift(P, d), d)
    m = {take(w, j): w for w in allowed}
    assert len(m) == len(allowed)
    f = {w: m[take(w, i)] for w in allowed}
    assert set(f.values()) == allowed
    return f


X, Y = map(successor, [(1, 0), (0, 1)])
assert all(X[Y[w]] == Y[X[w]] for w in allowed)
print("exact equality of language and explicit orbits, unique commuting permutations")

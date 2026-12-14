"""Re-evaluate all tight charges without the enumeration thresholds.
Shares the primitive tables and coordinate builders with the main checker.
"""

import sys
import json, numpy as np
from collections import Counter
from pathlib import Path
import check_wide as cw
from cross_geometry import O, D, plus, neg, shift, ball, G, act

s, P, H, C, sub, T = cw.setup("flux1-2171.json")
assert set(P) == ball(3) and len(P) == 37 and set(H) == ball(2) and len(H) == 19
assert len(C) == 7 and set(C) == ball(1)
assert [[P[i] for i in a] for a in sub] == [[plus(c, h) for h in H] for c in C]
b = json.load(open("hex2-compact.json"))
f = json.load(open("flux1-2171.json"))
bound = sum(abs(v) for v in b["coefficients"].values()) * (
    s // (7 * b["scale"])
) + 24 * sum(abs(v) for v in f["weights"].values())
print("primitive abs coefficient bound", bound)
assert bound * 19 < 2**61
# Undo subset sum transform on the actual sum of seven tables.
tot = T.sum(axis=0)
for i in reversed(range(19)):
    a = tot.reshape(-1, 2, 2**i)
    a[:, 1] -= a[:, 0]
assert not tot[0]
shape = Counter()
for k in np.flatnonzero(tot):
    R = {p for i, p in enumerate(H) if (int(k) >> i) & 1}
    shape[frozenset(shift(R, neg(min(R))))] += int(tot[k])
assert {k: v for k, v in shape.items() if v} == {frozenset([O]): s}
print("translation identity", s, len(np.flatnonzero(tot)))
# Check equivariance of the seven separate tables before using symmetry.
ids = np.arange(2**19)
for g in G:
    ix = sum(((ids >> i) & 1) << H.index(act(g, p)) for i, p in enumerate(H))
    for j, c in enumerate(C):
        assert np.array_equal(T[j], T[C.index(act(g, c)), ix])
M = sum(max(abs(int(t.min())), abs(int(t.max()))) for t in T) * 19
print("primitive sum abs", M)
layers = []
for name, unit, m in [
    ("opt37", 19, 7),
    ("pow48-shift", 19, 3),
    ("nest52-shift", 19, 2),
    ("motif61-exact", 1, 6),
    ("motif70-exact", 1, 2),
]:
    a = dict(np.load(name + ".npz"))
    if m == 7:
        flux = cw.overlap(P, (1, 0))
    else:
        old = P
        P, sub, flux = cw.geometry(a, P)
        assert bool(a["full"]) and len(sub) == m
        M *= m
        s *= m * int(a.get("base_mult", 1))
        assert all(
            any(
                [plus(act(g, x), plus(P[r[0]], neg(act(g, old[0])))) for x in old]
                == [P[i] for i in r]
                for g in G
            )
            for r in sub
        )
    assert s == int(a["scale"]) and len(P) == len(set(P))
    idx = {p: i for i, p in enumerate(P)}
    tests = set()
    for p in P:
        for d in D | {O}:
            q = plus(p, d)
            R = shift(ball(1), p)
            if p != q:
                R = (R ^ shift(ball(1), q)) | {p, q}
            if R <= set(P):
                tests.add(sum(1 << idx[x] for x in R))
    assert sorted(tests) == cw.clauses(P)
    for u, v in zip(flux[::2], flux[1::2]):
        assert any(
            all(
                plus(act(g, P[i]), plus(P[v[0]], neg(act(g, P[u[0]])))) == P[j]
                for i, j in zip(u, v)
            )
            for g in G
        )
    W = {
        sum(int(x) << (64 * j) for j, x in enumerate(np.atleast_1d(k))): int(t) * unit
        for k, t in zip(a["nodes"], a["value"])
    }
    assert len(W) == len(a["nodes"]) == len(a["value"]) and max(W) < 2 ** len(flux[0])
    M += len(flux) * max(map(abs, W.values()))
    print(len(P), len(tests), len(flux) // 2, len(flux[0]), len(W), s * unit, M)
    assert M < 2**61
    assert (
        M
        == [
            13049684308176,
            43103166671412,
            86206333343888,
            596328197708712,
            1204309597448184,
        ][len(layers)]
    )
    layers.append((sub, flux, W, tests))
assert P == sorted(ball(4) | shift(ball(4), (1, 0)))
assert s * 21 == 95 * int(a["bound"])


# Recompute all equality scores using byte rows and no seed or cutoff.
def project(rows, indices):
    return np.packbits(rows[:, indices], axis=1, bitorder="little")


def keys(rows, indices):
    return [int.from_bytes(v, "little") for v in project(rows, indices).tolist()]


def scores(rows, k):
    sub, flux, W, tests = layers[k]
    out = np.zeros(len(rows), dtype=np.int64)
    for j, h in enumerate(flux):
        out += (-1) ** j * np.array(
            [W.get(v, 0) for v in keys(rows, h)], dtype=np.int64
        )
    if k == 0:
        for j, h in enumerate(sub):
            out += 19 * T[j, keys(rows, h)]
    else:
        children = np.concatenate([project(rows, h) for h in sub])
        width = children.shape[1]
        values, inv = np.unique(
            np.ascontiguousarray(children).view("V" + str(width)).ravel(),
            return_inverse=True,
        )
        vals = scores(
            np.unpackbits(
                values.view("u1").reshape(-1, width), axis=1, bitorder="little"
            )[:, : len(sub[0])],
            k - 1,
        )
        out += vals[inv].reshape(len(sub), len(rows)).sum(axis=0)
    print("scores", rows.shape, out.min(), out.max())
    return out


raw = np.fromfile(sys.argv[1], dtype="u1").reshape(-1, 16)
rows = np.unpackbits(raw, axis=1, bitorder="little")[:, :70]
for mask in layers[-1][-1]:
    assert rows[:, [j for j in range(70) if mask >> j & 1]].any(axis=1).all()
assert len(rows) == 72917 and np.all(scores(rows, 4) == 107296358400000)
print("all tight charges and hitting constraints verified")

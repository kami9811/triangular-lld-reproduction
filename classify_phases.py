"""Use the domain of all tight lenses to recover all stationary zero-energy configurations."""

import json, sys
from pathlib import Path
from fractions import Fraction
from collections import Counter

sys.path.insert(0, str(Path(__file__).resolve().parent / "upper"))
from extend_crystal import extend, prune, repgroup, transform


def neighborhood(pts, words, d):
    ids = {p: i for i, p in enumerate(pts)}
    dx, dy = d
    pairs = [
        (i, ids[x - dx, y - dy])
        for i, (x, y) in enumerate(pts)
        if (x - dx, y - dy) in ids
    ]
    left = sum(1 << i for i, j in pairs)
    right = sum(1 << j for i, j in pairs)
    perm = [0] * len(pts)
    for i, j in pairs:
        perm[j] = i
    M = {}
    for w in words:
        M.setdefault(transform(w & right, perm), []).append(w)
    return {w: M.get(w & left, []) for w in words}


def classify(pts, words, output=None):
    if not words:
        raise ValueError("cannot classify an empty set of words")
    X, Y = [neighborhood(pts, words, d) for d in [(1, 0), (0, 1)]]
    print(
        "right neighbor counts",
        Counter(map(len, X.values())),
        "up",
        Counter(map(len, Y.values())),
        flush=True,
    )
    if not all(len(u) == 1 for T in [X, Y] for u in T.values()):
        return False
    x = {w: v[0] for w, v in X.items()}
    y = {w: v[0] for w, v in Y.items()}
    G = repgroup(pts)
    assert set(x.values()) == set(y.values()) == set(words) and all(
        x[y[w]] == y[x[w]] for w in words
    )
    free = set(words)
    ph = []
    C = pts.index((0, 0))
    while free:
        a = min(free)
        o = [a]
        free.remove(a)
        for w in o:
            for b in [x[w], y[w], *(transform(w, g) for g in G)]:
                if b in free:
                    o.append(b)
                    free.remove(b)
        vis = {a: (0, 0)}
        ll = [a]
        for w in ll:
            i, j = vis[w]
            for b, xy in [(x[w], (i + 1, j)), (y[w], (i, j + 1))]:
                if b not in vis:
                    vis[b] = xy
                    ll.append(b)
        H = []
        p = a
        while p not in H:
            H.append(p)
            p = x[p]
        assert p == a
        ww = len(H)
        p = y[a]
        hh = 1
        while p not in H:
            p = y[p]
            hh += 1
        s = (-H.index(p)) % ww
        assert len(vis) == ww * hh
        sensors = []
        row = a
        for j in range(hh):
            p = row
            for i in range(ww):
                if (p >> C) & 1:
                    sensors.append([i, j])
                p = x[p]
            row = y[row]
        density = Fraction(len(sensors), ww * hh)
        print(
            "D6+translations orbit",
            len(o),
            "primitive HNF lattice",
            (ww, hh, s),
            "weight",
            len(sensors),
            "density",
            density,
            flush=True,
        )
        assert density == Fraction(21, 95)
        # Direct infinite-lattice test, independent of the zero-energy characterization.
        from verify_witness import STEPS

        ss = set(map(tuple, sensors))

        def sensor(i, j):
            q, r = divmod(j, hh)
            return ((i - s * q) % ww, r) in ss

        def signature(i, j):
            return {(i + a, j + b) for a, b in [(0, 0), *STEPS] if sensor(i + a, j + b)}

        for i in range(ww):
            for j in range(hh):
                sig = signature(i, j)
                assert sig
                for dx, dy in STEPS:
                    if not sensor(i, j) and not sensor(i + dx, j + dy):
                        assert sig != signature(i + dx, j + dy)
        ph.append(dict(orbit=len(o), index=ww * hh, w=ww, h=hh, s=s, sensors=sensors))
    if sorted((p["orbit"], p["index"], len(p["sensors"])) for p in ph) != [
        (570, 95, 21),
        (1140, 190, 42),
    ]:
        raise ValueError("periodic orbits differ from the reference run")
    print("all periodic equivalence classes", len(ph), flush=True)
    reference = Path(__file__).with_name("unrestricted-periodic-phases.json")
    if json.loads(reference.read_text()) != ph:
        raise ValueError("representatives differ from the fixed certificate")
    if output is not None:
        with Path(output).open("x") as f:
            json.dump(ph, f)
    return True


def run():
    a = json.loads(Path("tight70-ball-words.json").read_text())
    P = list(map(tuple, a["points"]))
    W = a["patterns"]
    for i in range(8):
        W = prune(P, W)
        print("radius", max(x for x, y in P), "surviving", len(W), flush=True)
        if classify(P, W):
            return
        P, W = extend(P, W)


if __name__ == "__main__":
    run()

"""Rebuild the triangular-grid local energies from exact coefficients and run the independent checker."""

if not __debug__:
    raise RuntimeError("Python assertions must be enabled")
import argparse
from collections import defaultdict
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np


def ball(r):
    return {
        (x, y) for x in range(-r, r + 1) for y in range(-r, r + 1) if abs(x - y) <= r
    }


def move(p, g):
    x, y = p
    if g >= 6:
        x, y = y, x
    for _ in range(g % 6):
        x, y = x - y, x
    return x, y


def translate(p, q):
    return p[0] + q[0], p[1] + q[1]


def clauses(sites):
    ids = {p: i for i, p in enumerate(sites)}

    def nb(p):
        return {translate(p, d) for d in ball(1)}

    tests = set()
    for p in sites:
        a = nb(p)
        for q in a:
            b = a if q == p else {p, q} | (a ^ nb(q))
            if b <= ids.keys():
                tests.add(sum(1 << ids[v] for v in b))
    return sorted(tests)


def reorder(mask, perm):
    return sum(1 << j for i, j in enumerate(perm) if mask >> i & 1)


def transform(tab):
    n = len(tab)
    for i in range(n.bit_length() - 1):
        step = 1 << i
        a = tab.reshape(-1, 2 * step)
        a[:, step:] += a[:, :step]


def setup(flux):
    f = json.loads(Path(flux).read_text())
    b = json.loads((Path(flux).parent / Path(f["base"]).name).read_text())
    outer = [tuple(p) for p in f["points"]]
    small = [tuple(p) for p in b["points"]]
    cs = [tuple(p) for p in f["centers"]]
    assert set(outer) == ball(3) and set(small) == ball(2) and set(cs) == ball(1)
    ix = {p: i for i, p in enumerate(small)}
    perms = [[ix[move(p, g)] for p in small] for g in range(12)]
    co = {int(k): v for k, v in b["coefficients"].items()}
    assert all({reorder(k, perm): v for k, v in co.items()} == co for perm in perms)
    shape = defaultdict(int)
    for k, v in co.items():
        pts = [p for i, p in enumerate(small) if k >> i & 1]
        # Translation sums suffice since symmetry of the coefficients was tested above.
        p0 = min(pts)
        shape[tuple(sorted((x - p0[0], y - p0[1]) for x, y in pts))] += v
    assert {k: v for k, v in shape.items() if v} == {((0, 0),): b["scale"]}
    den = b["scale"] * len(cs)
    scale = f["scale"]
    assert scale % den == 0
    table = np.zeros((len(cs), 1 << len(small)), dtype="<i8")
    for i in range(len(cs)):
        for k, v in co.items():
            table[i, k] = v * (scale // den)
    exact = np.zeros_like(table)
    for feature_id, w in f["weights"].items():
        e, j = divmod(int(feature_id), len(f["features"]))
        mode, key = f["features"][j]
        u, v = map(tuple, f["edges"][e])
        out = exact if mode else table
        for g in range(12):
            z = reorder(key, perms[g])
            out[cs.index(move(u, g)), z] += w
            out[cs.index(move(v, g)), z] -= w
    for row, bonus in zip(table, exact):
        transform(row)
        row += bonus
    sidx = {p: i for i, p in enumerate(outer)}
    loc = [[sidx[translate(c, p)] for p in small] for c in cs]
    assert loc == f["placements"]
    return scale, outer, small, cs, loc, table


def overlap(sites, d):
    loc = {v: i for i, v in enumerate(sites)}
    F = sorted(p for p in sites if translate(p, d) in loc)
    return [
        [loc[move(translate(p, offset), g)] for p in F]
        for g in range(12)
        for offset in ((0, 0), d)
    ]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("flux")
    p.add_argument("certificate")
    p.add_argument("--extra")
    p.add_argument("--dump")
    a = p.parse_args()
    s, outer, small, cs, local, table = setup(a.flux)
    obj = np.load(a.certificate)
    fac = int(obj.get("factor", 1))
    table *= fac
    s *= fac
    sparse = "method" in obj and str(obj["method"]) == "sparse-incoming"
    assert not int(obj.get("ground", 0))
    data = [" ".join(map(str, r)) for r in local]
    lines = [str(s), str(cs.index((0, 0))), *data]
    rs = clauses(outer)
    lines.extend([str(len(rs)), " ".join(map(str, rs))])
    proof = [obj] + ([np.load(a.extra)] if a.extra else [])
    lines.extend(
        [
            str(int(obj.get("cut", obj["bound"]))),
            str(int(obj["bound"])),
            str(len(proof)),
            str(int(sparse)),
        ]
    )
    for obj in proof:
        assert int(obj["scale"]) == s
        orient = overlap(outer, tuple(obj["d"]))
        lines.extend([str(len(orient[0])), *[" ".join(map(str, r)) for r in orient]])
        lines.append(str(len(obj["nodes"])))
        lines.extend(f"{k} {v}" for k, v in zip(obj["nodes"], obj["value"]))
    with tempfile.TemporaryDirectory() as tmp:
        loc = Path(tmp)
        table.tofile(loc / "tables")
        src = Path(__file__).with_suffix(".cpp")
        subprocess.run(
            ["c++", "-std=c++17", "-O3", str(src), "-o", str(loc / "audit")], check=True
        )
        subprocess.run(
            [str(loc / "audit"), str(loc / "tables")] + ([a.dump] if a.dump else []),
            input="\n".join(lines) + "\n",
            text=True,
            check=True,
        )


if __name__ == "__main__":
    main()

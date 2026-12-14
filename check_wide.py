"""Independent exhaustive assembly of full low-word dictionaries through radius four."""

from pathlib import Path
from fractions import Fraction
import sys, subprocess, tempfile, math, re, hashlib, os

if not __debug__:
    raise RuntimeError("Enable Python assertions for certificate checks.")
import numpy as np
from audit_flow import setup, overlap, clauses, move, translate


def symmetries(pts):
    group = []
    S = set(pts)
    u = min(pts)
    for g in range(12):
        v = min(move(p, g) for p in pts)
        offset = (u[0] - v[0], u[1] - v[1])
        f = lambda p, g=g, o=offset: translate(move(p, g), o)
        if {f(p) for p in pts} == S:
            group.append(f)
    return group


def packed(rows):
    return [" ".join(map(str, row)) for row in rows]


def geometry(c, old):
    shape = str(c.get("shape", "face"))
    mode = str(c["mode"])
    if shape == "lens4":
        regions = [old, [translate(p, (1, 0)) for p in old]]
    elif shape == "face4":
        regions = [
            old,
            [move(p, 1) for p in old],
            [translate(move(p, 2), (1, 0)) for p in old],
        ]
    elif shape == "diamond4":
        regions = [old, [(1 - x, -y) for x, y in old]]
    elif shape == "ball5":
        regions = [[move(p, g) for p in old] for g in range(6)]
    elif shape == "face":
        regions = [[translate(p, o) for p in old] for o in [(0, 0), (1, 0), (1, 1)]]
    elif shape == "diamond":
        regions = [old, [(1 - x, -y) for x, y in old]]
    elif shape == "ball4":
        regions = [[move(p, g) for p in old] for g in range(6)]
    else:
        raise ValueError(shape)
    pts = sorted(set().union(*map(set, regions)))
    ix = {p: i for i, p in enumerate(pts)}
    group = symmetries(pts)
    sm = symmetries(old)
    si = {p: i for i, p in enumerate(old)}
    op = [tuple(si[f(p)] for p in old) for f in sm]
    forms = {tuple(r[i] for i in t) for t in op for r in regions}
    images = {tuple(g(p) for p in r) for g in group for r in regions}
    assert images <= forms and {
        frozenset(g(p) for p in regions[0]) for g in group
    } == set(map(frozenset, regions))
    phi = {
        "shift": lambda p: translate(p, (1, 0)),
        "rot": lambda p: move(p, 1),
        "flip": lambda p: (1 - p[0], -p[1]),
    }[mode]
    F = [p for p in pts if phi(p) in ix]
    R = [phi(p) for p in F]
    paired = [tuple(g(p) for p in dom) for g in group for dom in (F, R)]
    for j in [0, 1]:
        forms0 = set(paired[j::2])
        assert all(tuple(h(p) for p in row) in forms0 for h in group for row in forms0)
    return (
        pts,
        [[ix[p] for p in r] for r in regions],
        [[ix[p] for p in r] for r in paired],
    )


def entry(pts, sub, flux, c, cut, cap):
    group = symmetries(pts)
    idx = {p: i for i, p in enumerate(pts)}
    gm = [[idx[h(p)] for p in pts] for h in group]
    tests = clauses(pts)
    return [
        f"{len(pts)} {len(sub)} {len(sub[0])}",
        *packed(sub),
        str(len(gm)),
        *packed(gm),
        str(len(tests)),
        " ".join(map(str, tests)),
        f"{len(flux) // 2} {len(flux[0])}",
        *packed(flux),
        str(np.count_nonzero(c["value"])),
        *(
            f"{int(k) if np.ndim(k) == 0 else (int(k[0]) + (int(k[1]) << 64))} {v}"
            for k, v in zip(c["nodes"], c["value"])
            if v
        ),
        f"{cut} {cap}",
    ]


def main(argv):
    if len(argv) != 1 and (len(argv) != 3 or argv[1] != "--tight"):
        raise SystemExit("usage: check_wide.py motif70-exact.npz [--tight FILE]")
    if sys.byteorder != "little":
        raise RuntimeError("Use a little-endian host")
    fn = Path(argv[0])
    here = Path(__file__).resolve().parent
    layers = []
    unit = 1
    while True:
        c = np.load(fn)
        z = np.load(str(c["source"]))
        u = dict(c)
        u["value"] = c["value"] * unit
        u["bound"] = int(c["bound"]) * unit
        nextunit = unit * int(c.get("base_mult", 1))
        layers.append((u, int(z["cut"]) * nextunit))
        unit = nextunit
        if str(c.get("shape", "face")) == "face":
            break
        fn = Path(str(z["source"]))
    layers.reverse()
    scale, pts, _, _, sub, table = setup(here / "flux1-2171.json")
    table *= unit
    prior = dict(np.load(here / "opt37.npz"))
    prior["value"] = prior["value"] * unit
    seq = [(pts, sub, overlap(pts, (1, 0)), prior, 2**61)]
    for c, cap in layers:
        pts, sub, flux = geometry(c, pts)
        scale *= len(sub) * int(c.get("base_mult", 1))
        assert scale == int(c["scale"])
        seq.append((pts, sub, flux, c, 2**61 if bool(c.get("full", False)) else cap))
    equality_output = (
        Path(argv[2]).resolve() if len(argv) == 3 and argv[1] == "--tight" else None
    )
    if equality_output is not None and equality_output.exists():
        raise FileExistsError("choose a new output path for the tight words")
    cut = int(seq[-1][3]["bound"])
    expected = Fraction(cut, scale)
    if equality_output is not None:
        cut += 1
    stages = []
    for pts, sub, flux, c, cap in reversed(seq):
        stages.append(entry(pts, sub, flux, c, cut, cap))
        if len(pts) > 37:
            cut = (cut + len(sub) - 1) // len(sub)
    lines = [str(len(stages))] + [t for group in reversed(stages) for t in group]
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp)
        table.tofile(p / "table")
        np.savez(
            p / "base.npz",
            d=(1, 0),
            scale=int(prior["scale"]),
            cut=(cut + unit - 1) // unit,
            bound=0,
            nodes=np.array([], np.uint64),
            value=np.array([], np.int64),
        )
        producer = subprocess.run(
            [
                sys.executable,
                str(here / "audit_flow.py"),
                str(here / "flux1-2171.json"),
                str(p / "base.npz"),
                "--dump",
                str(p / "seed"),
            ],
            check=True,
            stdout=subprocess.PIPE,
            text=True,
        )
        print(producer.stdout, end="", flush=True)
        counts = re.findall(r", legal low patterns ([0-9]+),", producer.stdout)
        if len(counts) != 1:
            raise RuntimeError("Missing or ambiguous count from the 37-site search")
        # The fixed raw list is emitted in DFS order, before symmetry expansion.
        if counts != ["13706"] or hashlib.sha256(
            (p / "seed").read_bytes()
        ).hexdigest() != (
            "dd0dd45f05d78cfb93b39d6b1c5e12fa83604bf0cfa544228a2e3ef2cb62a6ad"
        ):
            raise RuntimeError("unexpected raw 37-site list")
        lines[0] += " " + counts[0]
        subprocess.run(
            [
                "c++",
                "-std=c++17",
                "-O3",
                str(here / "check_wide.cpp"),
                "-o",
                str(p / "check"),
            ],
            check=True,
        )
        cmd = [str(p / "check"), str(p / "table"), str(p / "seed")]
        if equality_output is not None:
            cmd.append(str(p / "tight"))
        run = subprocess.run(
            cmd,
            input="\n".join(lines) + "\n",
            text=True,
            check=True,
            capture_output=True,
        )
        message = f"independently certified triangular local locating-domination density {expected} {float(expected)}"
        ref = "equality" if equality_output is not None else "exact"
        record = (here / f"motif70-independent-{ref}.log").read_text()
        if producer.stdout + run.stdout + message + "\n" != record:
            raise RuntimeError(
                "stage transcript differs from the archived run:\n" + run.stdout
            )
        if equality_output is not None:
            from audit_phases import load_equality_words

            load_equality_words(p / "tight")
            # Avoid publishing partial output, including across filesystems.
            with tempfile.NamedTemporaryFile(
                dir=equality_output.parent, delete=False
            ) as f:
                f.write((p / "tight").read_bytes())
            try:
                os.link(f.name, equality_output)
            finally:
                Path(f.name).unlink(missing_ok=True)
        print(run.stdout, end="")
        print(message, flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])

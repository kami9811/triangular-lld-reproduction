"""Classify all equality phases from the independently enumerated tight lenses."""

from pathlib import Path
from collections import Counter
from struct import iter_unpack
import hashlib, json, sys
from classify_phases import classify, neighborhood
from extend_crystal import ball, move, extend


def select(w, positions):
    return sum(((w >> j) & 1) << i for i, j in enumerate(positions))


def load_equality_words(checked):
    """Replay guard for the fixed certificate, not a proof of enumeration."""
    data = Path(checked).read_bytes()
    if len(data) != 72917 * 16:
        raise ValueError("wrong equality stream length")
    chunks = [data[i : i + 16] for i in range(0, len(data), 16)]
    if len(set(chunks)) != 72917:
        raise ValueError("duplicate equality word")
    if hashlib.sha256(b"".join(sorted(chunks))).hexdigest() != (
        "29996cfc04f54eb51c2a727d78bea08ec29e8424d01f4596395939dc8e1aa8d6"
    ):
        raise ValueError("equality words do not match the fixed certificate")
    return {lo + (hi << 64) for lo, hi in iter_unpack("<QQ", data)}


def rigid(checked, output=None):
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    root = ball(4)
    lens = sorted(set(root) | {(x + 1, y) for x, y in root})
    idx = {p: i for i, p in enumerate(lens)}
    bi = {p: i for i, p in enumerate(root)}
    W = load_equality_words(checked)
    assert (
        len(root) == 61
        and len(lens) == 70
        and W
        and all(w.bit_length() <= 70 for w in W)
    )
    views = [[idx[x + dx, y] for x, y in root] for dx in [0, 1]]
    f = [{w: select(w, s) for w in W} for s in views]
    group = [[bi[move(p, g)] for p in root] for g in range(12)]
    print("independently enumerated horizontal tight lenses", len(W), flush=True)
    old = None
    sweeps = 0
    while True:
        common = {f[0][w] for w in W} & {f[1][w] for w in W}
        B = {z for z in common if all(select(z, h) in common for h in group)}
        W = {w for w in W if all(m[w] in B for m in f)}
        sweeps += 1
        if old == (len(B), len(W)):
            break
        old = len(B), len(W)
    R = 2 * sweeps + 2
    print(
        "after support across the six directions",
        len(W),
        "lenses",
        len(B),
        "balls",
        sweeps,
        "sweeps, safe dependency radius",
        R,
        flush=True,
    )
    points = root
    for depth in range(4, 10):
        D = [p for p in ball(2) if p > (0, 0)]
        links = [neighborhood(points, B, p) for p in D + [(-x, -y) for x, y in D]]
        while True:
            nxt = {z for z in B if all(any(u in B for u in m[z]) for m in links)}
            if len(B) == len(nxt):
                break
            R += 2
            B = nxt
        print(
            "window radius",
            depth,
            "extendable",
            len(B),
            "dependency radius",
            R,
            flush=True,
        )
        if not B:
            raise ValueError("empty support during phase classification")
        if classify(points, B, output):
            if (depth, len(B), R) != (7, 1710, 43):
                raise ValueError(
                    "unexpected radius, language size or dependency radius"
                )
            # A window absent from the finite language forces one of these translated-orientated lens excesses.
            scale = 485388288000000
            windows = 12 * (1 + 3 * R * (R + 1))
            print(
                "stability coefficient",
                windows * scale,
                "(integer charge units)",
                flush=True,
            )
            return
        points, B = extend(points, sorted(B))
        B = set(B)
        R += 1
    raise AssertionError("deterministic continuations not found")


if __name__ == "__main__":
    if len(sys.argv) not in (2, 3):
        raise SystemExit("usage: audit_phases.py tight.bin [NEW_OUTPUT.json]")
    rigid(*sys.argv[1:])

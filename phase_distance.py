"""Exact Hamming separation of all 1,710 ground patterns, averaged on the 190 torus."""

if not __debug__:
    raise RuntimeError("Python assertions must be enabled")
from itertools import permutations, product
from fractions import Fraction
from pathlib import Path
import json

P = 190
dirs = {(1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, -1)}
sym = [
    (a, b, c, d)
    for (a, b), (c, d) in product(dirs, repeat=2)
    if abs(a * d - b * c) == 1 and (a + c, b + d) in dirs
]
assert len(sym) == 12
phases = json.loads(
    Path(__file__).with_name("unrestricted-periodic-phases.json").read_text()
)
best = Fraction(1)
for A, B in product(phases, repeat=2):
    w, m = A["w"], B["w"]
    As = {x for x, y in A["sensors"]}
    Bs = {x for x, y in B["sensors"]}
    dists = set()
    for a, b, c, d in sym:
        counts = [0] * m
        for x in range(P):
            for y in range(P):
                if (x - A["s"] * y) % w in As:
                    counts[((a - B["s"] * b) * x + (c - B["s"] * d) * y) % m] += 1
        for shift in range(m):
            overlap = sum(counts[(s + shift) % m] for s in Bs)
            dists.add(Fraction(2 * (sum(counts) - overlap), P * P))
    md = min(d for d in dists if d)
    best = min(best, md)
    print(w, m, "coincide", 0 in dists, "min_positive", md, "max", max(dists))
print("minimum distance among distinct phases", best)

"""Direct check of the 21/95 code. Standard library, no search code or solver."""

if not __debug__:
    raise RuntimeError("Python assertions must be enabled")
from collections import Counter
from fractions import Fraction

SENSORS = {
    6,
    13,
    15,
    23,
    27,
    30,
    35,
    39,
    44,
    46,
    52,
    55,
    61,
    63,
    68,
    72,
    77,
    80,
    84,
    92,
    94,
}
STEPS = [(1, 0), (0, 1), (1, 1), (-1, 0), (0, -1), (-1, -1)]


def sensor(x, y):
    return (x - 52 * y) % 95 in SENSORS


def signature(x, y):
    return {(x + a, y + b) for a, b in [(0, 0), *STEPS] if sensor(x + a, y + b)}


if __name__ == "__main__":
    signatures = Counter()
    separation = Counter()
    edges = 0
    for x in range(95):
        center = signature(x, 0)
        assert center
        signatures[len(center)] += 1
        for a, b in STEPS[:3]:
            if sensor(x, 0) or sensor(x + a, b):
                continue
            difference = center ^ signature(x + a, b)
            assert difference
            separation[len(difference)] += 1
            edges += 1
    assert Fraction(len(SENSORS), 95) < Fraction(2, 9)
    print("checked residues = 95, density =", Fraction(len(SENSORS), 95))
    print("nonempty signatures by size:", sorted(signatures.items()))
    print(
        "non-codeword edges =",
        edges,
        ", symmetric differences by size:",
        sorted(separation.items()),
    )

"""Regression test for the intermediate file used by the 70-site certificate.

Run in the verification directory with assertions enabled.
The subprocess hook only mutates a private seed produced for this test.
"""

if not __debug__:
    raise RuntimeError("Python assertions must be enabled")
from pathlib import Path
import subprocess
import tempfile
from unittest.mock import patch
import check_wide

original_run = subprocess.run


def run(command, **kwargs):
    if Path(command[0]).name != "check":
        return original_run(command, **kwargs)
    seed = Path(command[2])
    data = seed.read_bytes()
    if seed.name != "seed" or len(data) != 13706 * 8:
        raise RuntimeError("unexpected seed data")
    for label, payload, marker in [
        ("empty", b"", "incomplete seed stream"),
        ("missing one full word", data[:-8], "incomplete seed stream"),
        ("truncated word", data[:-1], "incomplete seed stream"),
        ("extra byte", data + b"X", "extra or unreadable seed data"),
        ("duplicate word", data[:8] + data[:-8], "duplicate seed word"),
        ("invalid word", b"\\xff" * 8 + data[8:], "seed outside 37-bit range"),
    ]:
        seed.write_bytes(payload)
        options = dict(kwargs, check=False, capture_output=True)
        result = original_run(command, **options)
        if (
            result.returncode == 0
            or marker not in result.stderr
            or "PASS all stages" in result.stdout
            or Path(command[3]).exists()
        ):
            raise RuntimeError((label, result.returncode, result.stderr[-150:]))
        print("REJECT", label, flush=True)
    raise TestComplete()


class TestComplete(Exception):
    pass


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as dest:
        with patch.object(check_wide.subprocess, "run", side_effect=run):
            try:
                check_wide.main(
                    ["motif70-exact.npz", "--tight", str(Path(dest) / "tight.bin")]
                )
            except TestComplete:
                print("PASS: all 6 fault cases stopped before certification")
            else:
                raise RuntimeError("test hook not called")

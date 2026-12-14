"""Check the immutable inputs and reproduce every finite claim in a scratch directory."""

from pathlib import Path
from tempfile import TemporaryDirectory
import argparse, hashlib, shutil, subprocess, sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--full",
        action="store_true",
        help="also run the lower-only cut and the two negative test suites",
    )
    parser.add_argument(
        "--quick",
        action="store_true",
        help="only check the manifest, representatives and finite quotient examples",
    )
    args = parser.parse_args()
    if args.quick and args.full:
        parser.error("choose one mode")
    if not __debug__ or sys.byteorder != "little":
        raise RuntimeError("use ordinary Python without -O on a little-endian machine")
    base = Path(__file__).resolve().parent
    with TemporaryDirectory() as work:
        root = Path(work)
        for line in (base / "SHA256SUMS").read_text().splitlines():
            expected, name = line.split("  ", 1)
            path = Path(name)
            if path.is_absolute() or ".." in path.parts:
                raise ValueError("invalid path")
            out = root / path
            out.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(base / path, out)
            if hashlib.sha256(out.read_bytes()).hexdigest() != expected:
                raise ValueError("checksum mismatch for " + name)
        print("SHA256SUMS verified", flush=True)

        def run(*argv, reference=None):
            print("Running", *argv, flush=True)
            p = subprocess.run(
                [sys.executable, "-B", *argv],
                cwd=root,
                stdout=subprocess.PIPE,
                check=True,
            )
            sys.stdout.buffer.write(p.stdout)
            sys.stdout.buffer.flush()
            if reference and p.stdout != (root / reference).read_bytes():
                raise ValueError("transcript differs from " + reference)

        run("upper/verify_witness.py")
        run("verify_tori.py")
        run("cross_tori.py")
        if args.quick:
            print("Quick checks passed. No density or classification replay requested.")
            return
        run(
            "check_wide.py",
            "motif70-exact.npz",
            "--tight",
            "tight.bin",
            reference="motif70-independent-equality.log",
        )
        run(
            "audit_phases.py",
            "tight.bin",
            "computed.json",
            reference="independent-phases.log",
        )
        if (root / "computed.json").read_bytes() != (
            root / "unrestricted-periodic-phases.json"
        ).read_bytes():
            raise ValueError("recovered representatives differ")
        run("cross_charge.py", "tight.bin")
        run("cross_language.py", "tight.bin")
        run("phase_distance.py", reference="phase-distance.log")
        if args.full:
            run(
                "check_wide.py",
                "motif70-exact.npz",
                reference="motif70-independent-exact.log",
            )
            run("test_seed_stream.py")
            run("test_equality_stream.py", "tight.bin")
        print("PASS: density, periodic classification and finite-quotient checks")


if __name__ == "__main__":
    main()

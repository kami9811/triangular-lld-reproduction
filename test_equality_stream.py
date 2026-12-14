"""After a full replay: python3 test_equality_stream.py tight.bin"""

if not __debug__:
    raise RuntimeError("Python assertions must be enabled")
from pathlib import Path
import sys
import tempfile
from audit_phases import load_equality_words
from classify_phases import classify


def expect_failure(label, f, message):
    try:
        f()
    except ValueError as exc:
        if message not in str(exc):
            raise
        print("REJECT", label)
    else:
        raise RuntimeError("accepted " + label)


def main(path):
    normal = load_equality_words(path)
    data = path.read_bytes()
    with tempfile.TemporaryDirectory() as root:
        tmp = Path(root) / "trial.bin"
        tmp.write_bytes(data[16:] + data[:16])
        if normal != load_equality_words(tmp):
            raise RuntimeError("record order changed the decoded set")
        print("PASS permutation")
        for label, trial, message in [
            ("empty", b"", "length"),
            ("missing record", data[16:], "length"),
            ("truncated record", data[:-1], "length"),
            ("extra byte", data + b"x", "length"),
            ("repeated record", data[16:32] + data[16:], "duplicate"),
            ("changed record", bytes([data[0] ^ 1]) + data[1:], "fixed certificate"),
        ]:
            tmp.write_bytes(trial)
            expect_failure(label, lambda: load_equality_words(tmp), message)
    expect_failure("empty classification", lambda: classify([], set()), "empty set")


if __name__ == "__main__":
    main(Path(sys.argv[1]))

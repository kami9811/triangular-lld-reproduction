# Local locating-domination on the triangular grid and its finite quotients

Version 1.1.0. This is the verification package for Yuta Kawakami's paper. The fixed source is https://github.com/kami9811/triangular-lld-reproduction/tree/v1.1.0 . The previous release v1.0.0 is preserved. See RESULT.txt for the mathematical argument.

## Replay

Extract the complete archive or check out the tag. On a little-endian machine with Python 3.10 or later, NumPy, and a C++17 compiler named c++ supporting unsigned __int128, run from this directory

```sh
python3 run.py --full
```

Use ordinary Python with assertions enabled. The driver copies the files listed in SHA256SUMS to a new temporary directory, checks their hashes, and runs all checks there. No LP solver, repository metadata, network access or private data are needed. We tested Python 3.12, NumPy 2.3 and Apple Clang 21. Allow several minutes. The output must end with "PASS: density, periodic classification and finite-quotient checks". A successful individual step is insufficient.

- With no argument the driver proves the lower bound and enumerates tight words in one run. The cutoff q+1 includes all words below q as well as all words of charge q.
- The full mode also runs the strict cutoff q alone and two fault-injection suites.
- The quick mode (`python3 run.py --quick`) checks the manifest, a witness and finite quotient examples. It skips the density and classification proofs.

## Inspect the stages

Run these commands from a fresh extraction to keep the output files. The two output names must not already exist.

```sh
python3 upper/verify_witness.py
python3 check_wide.py motif70-exact.npz --tight tight.bin
python3 audit_phases.py tight.bin computed.json
python3 cross_charge.py tight.bin
python3 cross_language.py tight.bin
python3 verify_tori.py
python3 cross_tori.py
python3 phase_distance.py
```

The discovery LP is not used. The coefficients in hex2-compact.json and flux1-2171.json define seven tables. audit_flow.py and audit_flow.cpp generate 13,706 raw 37-site candidates. The wide checker also expands the negative correction seeds. Its five dictionaries have 12,631, 39,801, 56,106, 74,218 and 72,917 entries for the equality run. The lowest final charge is 107296358400000 at scale 485388288000000. The direct strict run has a different penultimate dictionary (2,052 entries) and no final entry. The archived transcripts are checked separately. The stage potentials are opt37, pow48-shift, nest52-shift, motif61-exact and motif70-exact, all in NPZ format. Other NPZ files supply the original nesting and scale metadata.

The overlap calculation retains 1,710 radius-seven patterns. Two orbits have primitive cells of sizes 95 and 190. Representatives are compared to unrestricted-periodic-phases.json without overwriting it. cross_language.py independently joins patterns as byte strings and matches the entire set to the two explicit families. cross_charge.py checks symmetry, integer ranges and the charges of every retained word without pruning. It shares the primitive tables and coordinate builders. Neither auxiliary check independently repeats the initial search. phase_distance.py verifies an additional separation statistic.

verify_tori.py checks all 36,100 pairs of side residues modulo 190, the obstruction at index 285 and 2,605 finite constructions. cross_tori.py checks both fixed representatives on all 3,422 Hermite normal forms of index at most 64. These examples overlap. The proof for all lattices is in the article.

## Integrity and limitations

The verifier checks stream writes, counts, lengths, range, duplicates and fixed digests. The SHA-256 for the final data is computed after sorting the 16-byte little-endian records lexicographically. Regression values guard against file damage or unintended changes. The completeness proof uses thresholds, symmetry and integer evaluation in the article. For a separate integrity check run `shasum -a 256 -c SHA256SUMS` or `sha256sum -c SHA256SUMS`. test_seed_stream.py and test_equality_stream.py exercise damaged inputs in temporary directories only. The latter takes a valid tight.bin as its argument.

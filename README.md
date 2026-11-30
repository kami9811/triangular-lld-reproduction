# Local locating-domination in the triangular grid

This supplement verifies the optimal density 21/95, including aperiodic configurations, and classifies the periodic minimizers up to lattice isometry. Their primitive period cells have areas 95 and 190. See RESULT.txt for the translation-averaging argument, the finite patch enumeration and the file descriptions.

From the repository root on a little-endian machine, use Python 3.10 or later, NumPy and a C++17 compiler with unsigned 128-bit integers. No optimization solver is needed. From a ZIP extraction use the same commands.

```sh
python3 upper/verify_witness.py
python3 check_wide.py motif70-exact.npz --tight tight.bin
python3 audit_phases.py tight.bin
python3 phase_distance.py
```

The first command checks the density witness in the original grid. The second enumerates 72,917 oriented tight words. The third independently checks the overlap propagation and returns 1,710 radius-seven words in two symmetry classes. The last command checks the Hamming distances between labelled periodic configurations using the supplied phase data. The exact minimum positive fraction of differing sites is 18/95. All scripts and reference outputs needed for these commands are included.

Verify the distributed files with `shasum -a 256 -c SHA256SUMS` (or `sha256sum -c SHA256SUMS`).

# Arithmetic easiness V: quaternionic similarity and rational models

T. Banica and S. Pineda Montoya

## Computational checks

Use Python 3.10 or later with assertions enabled in this directory. The programs use the standard library only.

    python3 check.py

The runner compares each output with the adjacent text record, ignoring whitespace. See `checks.txt` for the expected summary and Section 12 of `162.pdf` for the scope of each check.

| Program | Reference output |
| --- | --- |
| `integral4.py` | `integral4.txt` |
| `arithmetic5.py` | `arithmetic5.txt` |
| `links4.py` | `links4.txt` |
| `compact.py` | `compact.txt` |
| `easiness-first.py` | `easiness-first.txt` |
| `centroid.py` | `centroid.txt` |
| `splitting.py` | `splitting.txt` |
| `records.py` | `records.txt` |

`integral4.py` runs the quaternion and parity checks. Its mark, profile and fusion checks occur in II.
`links4.py` retains the binary restriction test. The unrelated GPU and Fourier routines are excluded.

compact.py checks all allowed a up to 1000, then finds the first a with six division primes by exact trial division and checks its 32 classes.

centroid.py is adapted from Claude Opus 5.5's independent calculation. It solves the skew and centroid equations over the rationals for 16 models, then tests the local Killing forms using both roots of 7. The code checks the ranks and valuation precision before reading the Hilbert symbols.

splitting.py computes the first four simultaneous splitting primes and the six counts modulo 840 with a sieve of Eratosthenes and Euler's criterion. It checks the orientation counts for both parities of the number of real places and even set sizes from 2 to 14.

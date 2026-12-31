# Arithmetic easiness V: quaternionic similarity and rational models

**T. Banica and S. Pineda Montoya** (2026)

[Paper (PDF, 42 pages)](162.pdf) | [LaTeX source](162.tex) | [Code and reference files](code162/)

## Can every completion miss the distinction?

For any $m$, we construct $m$ distinct rational forms of $O_4^+$ that are compact at infinity and become isomorphic over every completion of the rationals. They have discriminant $7$ and the same projective form. Their Lie algebras of derivations distinguish them over the rationals.

We construct arbitrarily large families of locally isomorphic rational forms of the free orthogonal quantum group of rank 4. We also count global similarity classes of skew-Hermitian forms over quaternion division algebras with prescribed local classes.

## Reproducing the calculations

Use Python 3.10 or later with the standard library and assertions enabled. From the repository root, run

```sh
cd code162
python3 -B check.py
```

The [runner](code162/check.py) compares the output of 8 programs with their reference files, ignoring whitespace. See the [expected output](code162/checks.txt), the [program notes](code162/README.md) and [Section 12](162.pdf#page=40) for the scope of the calculations.

# Reproducing the computer-assisted estimates

[Paper](negative-borell.pdf) · [Reader’s guide](GUIDE.md) · [Reference output](verification/reference.txt) · [Repository](README.md)

The proof uses eight finite checks. The appendices explain why those checks suffice, including interpolation between grid points and bounds on infinite tails. The programs evaluate the finite conditions. They do not establish the mathematical reductions, the equality cases or the stability argument on their own.

## Run the checks

Start at the repository root. The reference run used 64-bit CPython 3.12.10 on Windows, NumPy 2.5.5 and python-flint 0.9.0. The two package versions are pinned in [requirements.txt](verification/requirements.txt). Installing them requires a compatible build for your platform. The checks themselves run locally without network access.

**Windows PowerShell** with Python 3.12 on the path

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r verification/requirements.txt
.\.venv\Scripts\python.exe verification/certify.py
```

**macOS or Linux** with Python 3.12 available as `python3.12`

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r verification/requirements.txt
.venv/bin/python verification/certify.py
```

Use standard Python with assertions enabled. The [launcher](verification/certify.py) rejects `-O`, `-OO` and optimized execution through `PYTHONOPTIMIZE`. It starts each check in a separate process and stops on the first failure. A successful run exits with code zero and ends with

```text
All listed finite checks passed.
```

Compare the preceding lines with [reference.txt](verification/reference.txt). A traceback, an inconclusive interval comparison or an interrupted run leaves the affected estimate unverified. To inspect a single check, use the same interpreter and replace `verification/certify.py` with the corresponding path below.

## What each program checks

| Appendix | Program | Evidence to inspect in the reference run |
| --- | --- | --- |
| [A](paper/appendices/six.tex) | [sixglobal.py](verification/sixglobal.py) | Ten rational substitutions and six rounds of bounds on the singular values. |
| [B](paper/appendices/scalar.tex) | [lower.py](verification/lower.py) | Exact recurrence comparisons and the conditions for the tail estimate through $s=0.98050$. |
| [C](paper/appendices/moments.tex) | [interior5.py](verification/interior5.py) | Four comparisons on each of 14 closed intervals covering $0.98050\le s\le0.99310$. Interval endpoints are printed in millionths. |
| [D.1](paper/appendices/radial-bounds.tex) | [young43.py](verification/young43.py) | Polynomial degrees and accepted leaves for the nine substitutions in the two-radius comparison. |
| [D.2](paper/appendices/radial-bounds.tex) | [fiveslopes.py](verification/fiveslopes.py) | 128 subdivisions per dyadic interval. The minimum lower bound, in units of $10^{-8}$ and rounded down, is 4,958. |
| [D.3](paper/appendices/radial-bounds.tex) | [centerstar.py](verification/centerstar.py) | 9,997 control boxes for the simultaneous comparisons. The transcript calls these “center vertices.” |
| [E.2](paper/appendices/angular.tex) | [price.py](verification/price.py) | The sign test for angular concavity at 24 parameter choices closes with 40 coefficient lists. |
| [E.2](paper/appendices/angular.tex) | [angularfive.py](verification/angularfive.py) | 598,279 support bounds across six meshes, a separate near-orthogonal check and 370 accepted rectangles after 1,693 corner tests. |

In Appendix C the four printed pairs give the deleted index and the stopping index for each recurrence. A deleted index of `-1` means that no index was removed. The signs of the comparisons, the stopping conditions and the overlapping coverage of the stated ranges are part of the proof.

## Arithmetic assumptions

The first seven checks reduce to integer and rational comparisons, including integer square-root bounds. In §D.1, FLINT constructs polynomials over the integers and NumPy stores arbitrary-precision Python integers in object arrays. The last check combines two types of interval enclosures.

- **Arb** encloses the support integrals at 180 bits and the integration weights at 160 bits. An upper value proposed from a rounded midpoint must exceed the whole enclosure before it is used.
- **Binary64** operations in [enclose.py](verification/enclose.py) assume IEEE 754 round-to-nearest arithmetic, correctly rounded basic operations and square roots, gradual underflow, and correct adjacent values from `nextafter`. Endpoints are widened outward. The final lower-bound accumulation uses directed lower estimates. Do not enable fast-math or flush-to-zero modes.

For the nearly orthogonal region the reported integer 90,437 means a lower bound of $9.0437\times10^{-6}$. It exceeds the acceptance threshold $6.3\times10^{-6}$, which in turn exceeds the interpolation loss $6\times10^{-6}$. These numbers refer to an auxiliary estimate on that region. They are **not** a numerical stability constant for Theorem 1.1.

For the rest of the matrix range, the code proposes parameter values and subdivides rectangles until their four corners pass. Appendix E supplies the concavity and interpolation arguments extending each successful test to the entire relevant region. The corner count includes rejected trials.

## Rebuild the manuscript

The [main TeX file](paper/negative-borell.tex) loads the sections and appendices by relative path. The references are included directly. The reference PDF was produced with Tectonic 0.17.0. From the repository root, write a separate copy under `build/` with

```sh
mkdir build
tectonic --outdir build paper/negative-borell.tex
```

The reference build set `SOURCE_DATE_EPOCH=1797984000` (23 December 2026 at 00:00 UTC). Set `$env:SOURCE_DATE_EPOCH = '1797984000'` in PowerShell or `export SOURCE_DATE_EPOCH=1797984000` in a POSIX shell before building to reproduce the timestamp. With the same cached TeX resources, rebuilding the distributed sources produced a byte-identical PDF.

Tectonic may download TeX resources on the first build. With a populated cache, add `--only-cached`. An alternative is to run `xelatex negative-borell.tex` twice inside `paper/` with the required packages installed. Font and TeX distribution versions can affect pagination and PDF metadata.

The [figure generator](figures/curve.py) uses only the standard library. It is independent of the paper build and the eight proof checks. See the [derivation and regeneration instructions](GUIDE.md#reproducing-the-curves).

## Check the distributed files

With Python 3.12, run `python verification/integrity.py` from the repository root to compare each listed file with [SHA256SUMS](SHA256SUMS). The manifest covers the distributed files except itself. It checks byte integrity, so an intentional edit or a different PDF build may change a digest. It provides no independent authentication of authorship.

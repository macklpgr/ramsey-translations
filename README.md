# Gaussian translations in the diagonal Ramsey descent

Mack Grenfell · 22 December 2026 · [Preprint](main.pdf) · [TeX including certificates](main.tex) · [Citation](CITATION.cff)

The proposed upper bound is **R(k,k) < 2.9660764ᵏ for all sufficiently large k**. No effective starting order is given. Keeping just the changes to prices gives 2.9810960. The translated tests use the same limiting colour across a family of Gaussian shifts.

## Scope

This paper relies on [Sukhatankar’s proposed proof](https://github.com/wamlat/swarm-math/tree/f1ae579423838533405f9c3c84d616667760427a/diagonal-ramsey-2.9921/RamseyLean) and the [earlier pooled-prices paper](https://github.com/macklpgr/ramsey-pooled-prices/releases/tag/v3). The graph extraction, analytic comparison and transfer arguments are written mathematics. The first supplement explains how to obtain the common limiting law. The numerical verifier assumes these mathematical inputs. It cannot detect a false analytic premise.

The graph-level Lean theorem in the earlier paper has base **2.982453**. The results here have narrower formal coverage.

## Reproduce the arithmetic

Use Python 3.10 or later with assertions enabled. No third-party Python dependencies are needed. Place checkouts of the two repositories alongside this one or set SWARM and POOLED to their root directories. Only pinned git objects are read. Uncommitted files and local branch names do not affect the replay. From this directory run

```sh
git clone --filter=blob:none --no-checkout https://github.com/wamlat/swarm-math.git ../swarm-math
git clone --filter=blob:none --no-checkout https://github.com/macklpgr/ramsey-pooled-prices.git ../ramsey-pooled-prices
shasum -a 256 -c SHA256SUMS
python3 -B replay.py
```

[Replay](replay.py) extracts the required inputs into a temporary directory using the two commits specified in the manuscript. It checks the hashes in [pins.json](pins.json), the three arrays embedded in the TeX source, the [damaged examples](mutations.log) and the two descents. The exact checker compares integer bounds and uses rational enclosures. [Full run](replay.log).

The two off-diagonal stages cover indices 57 to 81 and 81 to 122 on the grid with denominator 400. The translated stage uses twenty central intervals, three transported intervals and one outer column. It checks 2,160 terminal rectangles. Positive margins in the transcript concern finite tests only.

## Lean

[Ledger.lean](Ledger.lean) uses Lean 4.24.0 with Std. The 47 rows in [budgets.json](budgets.json) give the two prices, their two supports and total weight, all in trillionths. The Python run checks that the Lean list matches the recomputed rows. Lean proves the strict integer comparison for every row. [Ceilings.lean](Ceilings.lean) uses Mathlib v4.24.0. It bounds the two real exponentials by 32 repeated squarings with rational upper bounds. [Dependencies](axioms.txt).

```sh
lean -j1 Ledger.lean
# Run from a Mathlib v4.24.0 project with this file available.
lake env lean -j1 Ceilings.lean
```

Compile main.tex three times with pdfLaTeX. The supplementary arrays are comments at the end of the source.

## Provenance

Mack Grenfell directed the project. AI systems developed the argument and arithmetic and drafted the paper. OpenAI Codex assembled and reviewed the proof and prepared the verification files. No human mathematical verification, independent peer review or claim of priority is implied.

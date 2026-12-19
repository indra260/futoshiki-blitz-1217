# Futoshiki Blitz: Fastest Inequality Grid Solver

[![make.fun](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/indra260/futoshiki-blitz-1217/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/indra260/futoshiki-blitz-1217/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

Entry for the make.fun bounty
[Futoshiki Blitz: Fastest Inequality Grid Solver](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989):
solve batches of Futoshiki puzzles (Latin squares with inequality
clues, N = 4..8) in the least total CPU time.

## Approach

`main.py` (Python 3.13, standard library only) keeps each cell's
possible values as a bitmask and propagates to a fixed point before
branching:

- singleton elimination across row/column peers,
- inequality bound trimming (a greater neighbour keeps only values
  above the cell's minimum, a smaller one only below its maximum),
  with per-domain keep-masks precomputed for all 256 masks,
- static chain bounds from the longest inequality chain ending and
  starting at each cell, so propagation only seeds from singletons,
- hidden singles, scanned only in row/column units a change touched,
  using a once/twice bitmask sweep per unit,
- MRV branching (fewest remaining values first) with least-support
  value ordering.

It reads the batch from `/input/<id>.in` and writes the solved grids
to `/output/<id>.out` (the `MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR`
environment variables override those directories); run by hand with
no input directory it falls back to stdin/stdout.

## Verification

- All three public examples (`ex1-brief`, `ex2-edges`, `p1-practice`)
  reproduce the reference output byte for byte, deterministically.
- 380 fuzz puzzles (N = 4..8, random and minimal clue sets, including
  unsatisfiable corruptions) agree with an independent solution
  counter: 0 mismatches.
- In-process medians on this machine: `ex2-edges` 2.19 ms,
  `p1-practice` 8.92 ms; 48 generated minimal-clue 8x8 puzzles sum to
  27.2 ms of per-puzzle medians (median 0.31 ms, worst 5.44 ms).

## License

MIT — see [LICENSE](LICENSE).

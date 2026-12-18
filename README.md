# Futoshiki Blitz — Hidden-Single Inequality Solver

[![make.fun](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![Rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/indra260/futoshiki-blitz-1217/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![Reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/indra260/futoshiki-blitz-1217/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

A fast Python solver for batches of Futoshiki puzzles (Latin squares
with inequality clues), built for the make.fun Futoshiki Blitz bounty.

## How it works

- Each cell's remaining values are a bitmask.
- Longest inequality chains bound every cell before search starts: a
  chain of L smaller cells forces a value of at least L+1, a chain of
  L larger cells caps it at N-L.
- Queue-driven propagation: a cell reduced to one value removes it
  from its row and column; an inequality `a < b` trims `a` above `b`'s
  largest remaining value and `b` below `a`'s smallest.
- Hidden singles are forced at every search node — a value with only
  one possible cell left in a row or column goes there — which cuts
  the search tree by an order of magnitude on minimal-clue puzzles.
- Branching picks the cell with fewest values left and tries first the
  value fewest row/column mates can still take.

## Run

The program reads the batch from the only `.in` file in
`$MAKEFUN_INPUT_DIR` (default `/input`) and writes the solved grids to
the matching `.out` file in `$MAKEFUN_OUTPUT_DIR` (default `/output`).
Run by hand with no input directory, it reads stdin and writes stdout:

```sh
python3 -P -s main.py < sample.txt
```

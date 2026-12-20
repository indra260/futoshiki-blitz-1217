# Futoshiki Blitz — fastest inequality grid solver

[![make.fun](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/indra260/futoshiki-blitz-1217/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/indra260/futoshiki-blitz-1217/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

Single-file Python solver for batches of Futoshiki puzzles
(N = 4..8 Latin grids with `<` inequality clues, unique solution),
tuned for least total CPU time.

## How it works

- Each cell's candidates are a bitmask; popcount, extremes, and bit
  values come from 256-entry tables, so propagation loops never call
  int methods.
- Propagation cascades inline instead of through a task queue.
  Singleton elimination is batched per row and column: per peer only
  the cross unit's holder count moves (with its hidden-single check),
  and the singleton's own unit count is settled in one subtraction
  per side.
- Hidden singles are incremental: an exact holder count per unit and
  value is maintained on every shrink, so a count dropping to one
  assigns its holder immediately and a drop to zero is an instant
  contradiction. Inequality bounds trim both directions through
  keep-mask tables whenever an extreme value leaves a cell.
- Search branches on the fewest-candidates cell with inequality
  degree breaking ties. Values are tried in an order biased by the
  cell's inequality position (a cell that must sit above others
  tends to hold a large value) with peer support as a correction.
  Branch state is copied as small flat lists.
- Flat-integer parsing and bytearray output keep plumbing lean;
  per-size peer/unit tables are built once per batch.

Reads the batch from the input directory (`MAKEFUN_INPUT_DIR`,
falling back to `/input`, then stdin) and writes solved grids to
the output directory.

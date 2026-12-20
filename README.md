# Futoshiki Blitz — fastest inequality grid solver

[![make.fun](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/indra260/futoshiki-blitz-1217/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/indra260/futoshiki-blitz-1217/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

Single-file Python solver for batches of Futoshiki puzzles
(N = 4..8 Latin grids with `<` inequality clues, unique solution),
tuned for least total CPU time.

## How it works

- Bitmask domains seeded by static longest-chain inequality bounds.
- Queue propagation: singleton elimination is batched per row/column
  (only the cross-unit holder counts move), and inequality bounds
  trim both directions through keep-mask tables. Cells that cannot
  propagate further never enter the queue.
- Hidden singles are incremental: an exact holder count per unit and
  value is maintained on every shrink, so a count dropping to one
  assigns its holder immediately and a drop to zero is an instant
  contradiction.
- Search branches on the fewest-values cell (inequality degree breaks
  ties among two-value cells) and tries least-support values first.
  Branch state is copied as small flat lists.
- Flat-integer parsing and bytearray output keep plumbing lean.

Reads the batch from the input directory (`MAKEFUN_INPUT_DIR`,
falling back to `/input`, then stdin) and writes solved grids to
the output directory.

# Futoshiki Blitz: Fastest Inequality Grid Solver

[![make.fun · u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/c/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/seviragrup45/futoshiki-blitz-solver/rank.svg)](https://make.fun/c/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/seviragrup45/futoshiki-blitz-solver/reward.svg)](https://make.fun/c/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

Bounty: https://make.fun/c/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989

`main.py` (Python 3 standard library only, deterministic, no network) reads a
batch of Futoshiki puzzles from `/input/<id>.in` and writes the solved grids
to `/output/<id>.out`. Run by hand with no `/input` file, it reads the batch
from standard input and writes to standard output instead, so the public
sample works as `python3 main.py < sample.txt`.

## Solver

- Each cell's possible values are a bitmask domain. A work queue holds only
  the cells whose domain just shrank: a settled cell removes its value from
  its row and column, and each inequality `a < b` trims `a` below `b`'s
  largest remaining value and `b` above `a`'s smallest, so bounds propagate
  through empty cells (full arc consistency for the `<` relation).
- After the queue settles, rows and columns that changed are scanned for
  hidden singles — a value with exactly one possible cell is forced there —
  using once/twice bit tricks per unit, then propagation resumes.
- Search branches on a cell with the fewest candidates (MRV); ties go to the
  cell with the most still-open inequality neighbours, scanning in an order
  ranked by inequality degree and longest inequality chain. Values are tried
  from the end the cell's inequalities point to (small first when it must be
  smaller than its neighbours, large first otherwise).
- Input is parsed in one `map(int, data.split())` pass and the answer is
  built as a single `bytearray` written once.

Heavier inference (naked/hidden subsets, all-different matching) and other
value orderings were measured on generated minimal puzzles and dropped:
in Python their per-node cost outweighed the nodes they saved. Hidden
singles plus the degree/chain branching order cut measured solve time on
generated 8x8 batches by roughly 3-4x against queue propagation with plain
MRV.

## Tests

- The public sample from the brief reproduces the expected grid exactly, and
  all three public examples (brief, edge file, 31-puzzle practice file)
  match their reference outputs byte for byte, in both stdin mode and
  `/input` -> `/output` mode.
- Self-generated batches (random Latin squares, inequality clues read off
  neighbouring cells, givens added until the solution is unique, then clues
  removed one at a time while uniqueness holds, verified by counting
  solutions): 32 minimal 8x8 puzzles, 30 mixed 4x4-8x8 puzzles, 8 hard
  8x8 puzzles with few givens and many inequalities, plus six further
  batches mirroring the hidden-test shapes. Every output was checked
  independently (Latin rows/columns, givens kept, every inequality holds,
  equals the generating square) and is deterministic across runs.
- Local timings (best of repeated runs, this machine): 32 minimal 8x8 in
  about 19 ms in-process (about 49 ms as a subprocess including Python
  start), 8 hard 8x8 in about 22 ms in-process — far inside the 1.9 s
  per-test cap.

Licensed under MIT; see the LICENSE file beside this one.

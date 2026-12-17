[![make.fun](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/Kikuk00/makefun-u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/Kikuk00/makefun-u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

# Queue-propagated bitmask bounds + hidden singles, MRV/inequality-degree branching — 31 practice puzzles in ~9 ms

Fast batch Futoshiki solver (Python 3.13, standard library only).

Each cell's possible values are a bitmask. A work queue propagates every
shrinkage: a singleton value leaves its row and column, each inequality
`a < b` trims `a` below `b`'s maximum and `b` above `a`'s minimum (so bounds
travel through empty cells along inequality chains), and any row or column
whose cells changed is rechecked for hidden singles. Search branches on a
minimum-remaining-values cell, breaking ties toward the cell with the most
inequalities, and tries larger values first. The 31 practice puzzles solve
in ~9 ms in-process.

Reads the batch from `/input/<id>.in` and writes the solved grids to
`/output/<id>.out`; with no `/input` file it falls back to stdin/stdout for
local sample runs.

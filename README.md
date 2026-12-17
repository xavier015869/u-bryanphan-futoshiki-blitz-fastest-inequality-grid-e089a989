# u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989

[![competition](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/xavier015869/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/xavier015869/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

Futoshiki Blitz: solve batches of Futoshiki puzzles as fast as possible.
Each puzzle is an N by N grid (4 <= N <= 8) to fill with 1..N so every
row and column holds each number once, every given number is kept, and
every inequality `grid[r1][c1] < grid[r2][c2]` holds. Every puzzle has
exactly one solution.

## How it runs

`python3 -P -s main.py` reads the batch from the single file in
`/input/<id>.in` and writes the solved grids, in input order, to
`/output/<id>.out`. When `/input` is absent or empty (a local check),
it reads stdin and writes stdout instead, so
`python3 main.py < sample.txt` works by hand. Standard library only,
deterministic: two runs write identical bytes.

## Algorithm

Each cell's possible values are a bitmask domain. Propagation is
queue-driven: only cells whose domain just shrank are processed. A
singleton removes its value from all row/column peers; an inequality
`a < b` trims `a` below `b`'s largest remaining value and `b` above
`a`'s smallest, so bounds travel through empty cells. Rows and
columns touched by a shrink are rescanned for hidden singles (a value
that fits in only one cell of the unit) and for a value that fits
nowhere. Branching picks the cell with the fewest values left (MRV),
ties broken by dynamic degree (open peers, inequality neighbours
counted double), trying values smallest first — or largest first when
the cell is mostly the larger side of its inequalities. Domains are
copied per branch (at most 64 small ints).

Measured design choices on the practice file plus 100 self-generated
minimal-clue puzzles (7x7/8x8, no-inequality, and many-inequality
batches): hidden singles cut search nodes from 1378 to 160 on the
practice file and roughly halved its solve time; naked pairs reduced
nodes further but were slower overall, so they are not used;
inequality-direction value ordering and dynamic-degree tie-breaking
each reduced nodes versus plain smallest-first/first-cell branching.

## Measured results (local machine, Python 3.12)

- All three public examples (`ex1-brief`, `ex2-edges`, `p1-practice`)
  byte-identical to the reference outputs, in both stdin mode and
  `/input` -> `/output` file mode.
- Practice file (31 puzzles): best 42.1 ms per whole run including
  interpreter start (median 44.0 ms), against a 1.9 s cap; a
  do-nothing Python run measured 24.5 ms best on the same machine.
- Self-generated stress batches (minimal clues, unique solutions),
  whole runs including interpreter start, best of 15: 20 hard 8x8 in
  38.7 ms, 15 many-inequality 8x8 in 41.8 ms, 30 mixed-size in
  39.8 ms. All outputs matched the generator's solutions.
- Fuzz: 412 cases (unique minimal-clue puzzles of every size 4..8,
  no-inequality, no-given, and full-given degenerates), every solution
  checked against all rules, givens, and inequalities; 102 small cases
  also compared against an independent brute-force solver. 0
  mismatches. A 32-puzzle batch run twice through stdin produced
  byte-identical output both times.

## Files

- `main.py` — the whole solver.
- `LICENSE` — MIT.
- `.makefun/owner.json` — payout wallet.

Built for make.fun: https://make.fun/r/9d3wsaqp

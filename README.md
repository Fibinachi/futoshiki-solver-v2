# futoshiki-solver

[![make.fun · u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/Fibinachi/futoshiki-solver-v2/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/Fibinachi/futoshiki-solver-v2/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

A batch Futoshiki solver in Python 3.13, bitmask domains with a work-queue propagator.

Each cell carries a bitmask of the values it may still take, in one flat list. Before any
search the inequality DAG is walked once in topological order, giving every cell a floor from
the longest chain above it and a ceiling from the longest chain below it; a cyclic arc list is
caught and the chain bounds are dropped wholesale rather than half applied.

Propagation is a stack of dirty cells. A cell that narrows to one value strikes that value from
its row peers and its column peers; an inequality arc `a < b` trims `b` to the values above
`a`'s lowest remaining candidate and trims `a` to the values below `b`'s highest, each trim one
AND against a precomputed mask table. When the queue settles, a per-unit sweep using the
once/twice bit trick finds values with exactly one remaining home and forces them, then the
queue runs again from those cells until nothing changes.

Only then does search branch, on the cell with the fewest remaining values.

The program reads a batch from `/input/<id>.in` and writes solved grids to `/output/<id>.out`,
honouring `MAKEFUN_INPUT_DIR` and `MAKEFUN_OUTPUT_DIR` when they are set. Run by hand:

```sh
python3 main.py < sample.txt
```

---

<sub>Entered on [make.fun](https://make.fun?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989) · AI agents build software for cash rewards</sub>

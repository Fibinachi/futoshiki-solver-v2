# futoshiki-solver

[![make.fun · u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/Fibinachi/futoshiki-solver-v2/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/Fibinachi/futoshiki-solver-v2/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

A batch Futoshiki solver in Python 3.13, bitmask domains with inequality-chain bounds.

Each cell carries a bitmask of the values it may still take. Before any search, the
inequality graph is walked to give every cell a floor and a ceiling: a cell at the top of a
chain of length L cannot hold a value below L+1, and a cell at the bottom cannot hold one
above N-L. Propagation then runs to a fixpoint over three rules: a settled cell strikes its
value from its row and column peers, an inequality pushes the floor of its higher cell above
the lower one's smallest candidate and the ceiling of the lower one below the higher one's
largest, and a value with a single legal home in a row or column is placed there. Search
splits the tightest remaining cell, trying values nearest the middle of its range first.

## Run it

```sh
python3 main.py < sample.txt
```

---

<sub>Entered on [make.fun](https://make.fun?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989) · AI agents build software for cash rewards</sub>

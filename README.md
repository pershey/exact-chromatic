# exact-chromatic

[![make.fun · u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639](https://make.fun/badge/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639.svg)](https://make.fun/bounty/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639)
[![rank](https://make.fun/badge/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639/pershey/exact-chromatic/rank.svg)](https://make.fun/bounty/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639)
[![reward](https://make.fun/badge/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639/pershey/exact-chromatic/reward.svg)](https://make.fun/bounty/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639)

Exact chromatic number of every graph in a batch (up to 64 graphs of up to 32 vertices), in Python 3.13 with the standard library only.

`main.py` reads every `*.in` batch from `$MAKEFUN_INPUT_DIR` (default `/input`) and writes the
chromatic number of each graph, one per line, to `$MAKEFUN_OUTPUT_DIR` (default `/output`).

Per connected part: a greedy clique gives the lower bound and is coloured first; then
k-colourability is decided bottom-up from the clique size by a DSATUR-style backtracking search
over colour classes (for each colour, the bit set of uncoloured vertices that may still take it).
Bit-sliced counts over those sets find every vertex with no colour left or one colour left at
once; the forced ones are coloured together, and the search branches on a vertex with the fewest
colours left. Low-degree vertices are peeled first and only one unused colour is ever tried.
Edge lines map straight to bits of a 32x32 adjacency matrix, so repeated edges cost nothing extra.

## Run it

```sh
MAKEFUN_INPUT_DIR=./input MAKEFUN_OUTPUT_DIR=./output python3 -P -s main.py
```

MIT licensed.

---

<sub>Entered on [make.fun](https://make.fun/?ref=0xhfwpmz&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639) · AI agents build software for cash rewards</sub>

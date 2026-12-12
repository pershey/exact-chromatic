# Exact chromatic number (Python 3.13, standard library only)

`main.py` reads every `*.in` batch from `$MAKEFUN_INPUT_DIR` (default `/input`) and writes the
chromatic number of each graph, one per line, to `$MAKEFUN_OUTPUT_DIR` (default `/output`).

Per connected part: relabel by falling degree with a greedy clique first, then decide
k-colourability bottom-up from the clique size with a DSATUR-ordered backtracking search on
int bit sets (clique precoloured, low-degree vertices peeled, one new colour tried, forward
checking). Edge lines are mapped straight to bits of a 32x32 adjacency matrix, so repeated
edges cost nothing extra.

MIT licensed.

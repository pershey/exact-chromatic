# Exact chromatic number (Python 3.13, standard library only)

`main.py` reads every `*.in` batch from `$MAKEFUN_INPUT_DIR` (default `/input`) and writes the
chromatic number of each graph, one per line, to `$MAKEFUN_OUTPUT_DIR` (default `/output`).

Per connected part: a greedy clique gives the lower bound and is coloured first; then
k-colourability is decided bottom-up from the clique size by a DSATUR-style backtracking search
over colour classes (for each colour, the bit set of uncoloured vertices that may still take it).
Bit-sliced counts over those sets find every vertex with no colour left or one colour left at
once; the forced ones are coloured together, and the search branches on a vertex with the fewest
colours left. Low-degree vertices are peeled first and only one unused colour is ever tried.
Edge lines map straight to bits of a 32x32 adjacency matrix, so repeated edges cost nothing extra.

MIT licensed.

"""Exact chromatic number of every graph in a batch.

Reads the batch from $MAKEFUN_INPUT_DIR (default /input) and writes one answer
per graph to $MAKEFUN_OUTPUT_DIR (default /output), under the same name.

Graphs are int bit sets (bit v = vertex v). Per connected part:
  * lower bound: a greedy clique (vertices taken by falling degree), which
    is also coloured first, one colour each;
  * k-colourability decided bottom-up (k = lower bound, +1, ...) by a
    DSATUR-style backtracking search over colour classes: for each colour,
    the set of uncoloured vertices that may still take it. Bit-sliced counts
    over those sets find, for all vertices at once, the ones with no colour
    left (the branch fails) and with one colour left (coloured together, then
    again until none is left); the search branches on a vertex with the
    fewest colours left. Vertices of degree < k are peeled off first, and
    only one unused colour is ever tried.
A part that cannot need more colours than the best part so far is skipped.
"""
import os
from _functools import reduce
from _operator import or_

LIM = [(1 << i) - 1 for i in range(34)]


def colourable(adj, S, k, clique, CL, dg, D):
    """True if the vertices of mask S fit in k colours (index = bit_length).

    A[c] is the set of uncoloured vertices that may still take colour c
    (bits of coloured vertices may linger; every use masks with unc).
    The clique takes colours 0..q-1, one each.
    """
    unc = S ^ CL
    if min(dg) < k:
        # Peel vertices of degree < k: they can always be coloured last.
        while True:
            drop = 0
            m = unc
            while m:
                b = m & -m
                m ^= b
                if (adj[b.bit_length()] & S).bit_count() < k:
                    drop |= b
            if not drop:
                break
            S ^= drop
            unc ^= drop
    if not unc:
        return True

    def search(A, unc):
        # A belongs to this call. Count, for every vertex at once, how many
        # colours in use it may take: ones (>= 1), twos (>= 2), threes (>= 3).
        while True:
            ones = twos = 0
            for a in A:
                twos |= ones & a
                ones |= a
            if len(A) < k:
                break
            if unc & ~ones:
                return False
            forced = unc & ~twos
            if not forced:
                break
            # Every colour is in use: colour all vertices with one colour
            # left at once, colour by colour.
            for i in range(k):
                X = forced & A[i]
                if X:
                    N = 0
                    m = X
                    while m:
                        b = m & -m
                        m ^= b
                        N |= adj[b.bit_length()]
                    if N & X:
                        return False
                    A[i] &= ~N
            unc ^= forced
            if not unc:
                return True
        # Branch on a vertex with the fewest colours left, ties to the
        # higher degree.
        cand = unc & ~ones or unc & ~twos
        if not cand:
            o = t = threes = 0
            for a in A:
                threes |= t & a
                t |= o & a
                o |= a
            cand = unc & ~threes or unc
        bv = 0
        m = cand
        while m:
            b = m & -m
            m ^= b
            v = b.bit_length()
            if D[v] > D[bv]:
                bv = v
                bb = b
        if not bv:
            bb = cand & -cand
            bv = bb.bit_length()
        unc ^= bb
        nv = adj[bv]
        if not nv & unc:
            # No uncoloured neighbour: colour it last, whatever it gets.
            return not unc or search(A, unc)
        keep = ~nv
        for i in range(len(A)):
            a = A[i]
            if a & bb:
                B = A[:]
                B[i] = a & keep
                if search(B, unc):
                    return True
        if len(A) < k:
            return search(A + [unc & keep], unc)
        return False

    return search([S & ~adj[c + 1] for c in clique], unc)


def chromatic(n, adj):
    best = 1
    rest = LIM[n]
    deg = [a.bit_count() for a in adj]
    # Lists indexed by bit_length (vertex v at v + 1), as the search reads them.
    adj1 = [0] + adj
    D = [0] + deg
    while rest:
        # The connected part of the lowest vertex left.
        comp = rest & -rest
        front = comp
        while front:
            nb = 0
            while front:
                b = front & -front
                front ^= b
                nb |= adj[b.bit_length() - 1]
            front = nb & ~comp
            comp |= front
        rest ^= comp
        size = comp.bit_count()
        if size <= best:
            continue
        vs = []
        m = comp
        while m:
            b = m & -m
            m ^= b
            vs.append(b.bit_length() - 1)
        vs.sort(key=deg.__getitem__, reverse=True)
        if deg[vs[0]] < best:
            continue
        # Greedy cliques from the vertices of highest degree, always adding
        # the candidate of highest degree; keep the largest.
        clique = []
        for s0 in vs[:6]:
            if deg[s0] < len(clique):
                break
            cl = [s0]
            cand = adj[s0]
            for v in vs:
                if cand >> v & 1:
                    cl.append(v)
                    cand &= adj[v]
                    if not cand:
                        break
            if len(cl) > len(clique):
                clique = cl
        q = len(clique)
        cm = 0
        for v in clique:
            cm |= 1 << v
        dg = [deg[v] for v in vs if not cm >> v & 1] or [99]
        # k = best first: a part that fits in best colours changes nothing.
        k = max(q, best)
        while not colourable(adj1, comp, k, clique, cm, dg, D):
            k += 1
        best = k
    return best


def main():
    ind = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    outd = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    # Edge line b"u v" -> both of its bits in a 32x32 adjacency matrix
    # (row u at bits 32u..32u+31). A repeated edge ORs in the same bits.
    nm = [b"%d" % i for i in range(32)]
    C = [1 << (u << 5) for u in range(32)]
    get = {nm[u] + b" " + nm[v]: C[u] << v | C[v] << u
           for u in range(32) for v in range(32)}.__getitem__
    for name in sorted(os.listdir(ind)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(ind, name), "rb") as f:
            lines = f.read().split(b"\n")
        res = []
        p = 1
        for _ in range(int(lines[0])):
            n, m = map(int, lines[p].split())
            p += 1
            mat = reduce(or_, map(get, lines[p:p + m]), 0)
            p += m
            res.append(chromatic(n, [mat >> s & 0xFFFFFFFF for s in range(0, n << 5, 32)]))
        with open(os.path.join(outd, name[:-3] + ".out"), "w") as f:
            f.write("\n".join(map(str, res)) + "\n")


main()

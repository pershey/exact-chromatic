"""Exact chromatic number of every graph in a batch.

Reads the batch from $MAKEFUN_INPUT_DIR (default /input) and writes one answer
per graph to $MAKEFUN_OUTPUT_DIR (default /output), under the same name.

Per connected part of a graph:
  * vertices relabelled by falling degree, adjacency held as int bit sets
    (index = bit_length, so slot 0 is unused);
  * lower bound: a greedy clique, which is also coloured first;
  * k-colourability decided bottom-up (k = lower bound, +1, ...) by a
    DSATUR-ordered backtracking search with forward checking: vertices of
    degree < k are peeled off first, only one unused colour is ever tried,
    and a vertex left with no colour fails the branch at once.
A part that cannot need more colours than the best part so far is skipped.
"""
import os
from _functools import reduce
from _operator import or_

LIM = [(1 << i) - 1 for i in range(34)]
# LKS[k][used]: the colours a vertex may take when `used` are in use.
LKS = [[LIM[min(u + 1, k)] for u in range(k + 1)] for k in range(33)]
# THS[k][used]: av[v].bit_count() of a vertex with one choice left.
THS = [[max(k - u, 1) for u in range(k + 1)] for k in range(33)]


def colourable(adj, S, k, q, dg):
    """True if the vertices of mask S (bit i-1 = vertex i) fit in k colours.

    Vertices 1..q form a clique; vertex i of it takes colour i-1, so the
    colours a vertex u loses to the clique are just adj[u] & (bits 0..q-1).
    """
    Q = LIM[q]
    unc = S ^ Q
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
    # F[c]: the vertices next to a vertex of colour bit c-1 (index = bit_length).
    F = adj[:q + 1] + [0] * (k - q)
    LK = LKS[k]
    TH = THS[k]

    def search(av, unc, used, fr):
        # av[v]: the colours v may still take, of k. Colours not yet in use
        # are free for every vertex, so av[v].bit_count() ranks vertices as
        # their number of choices does; TH[used] is that count for one choice.
        f = fr & unc
        if f:
            # A vertex with one colour left goes first.
            bb = f & -f
            bv = bb.bit_length()
        else:
            # The vertex with the fewest colours left; ties to the lowest
            # label, i.e. the highest degree.
            t = TH[used]
            best = 99
            m = unc
            while m:
                b = m & -m
                m ^= b
                v = b.bit_length()
                c = av[v].bit_count()
                if c < best:
                    best = c
                    bv = v
                    bb = b
                    if c <= t:
                        break
        unc ^= bb
        nb = adj[bv] & unc
        choices = av[bv] & LK[used]
        if not nb:
            # No uncoloured neighbour: any colour will do, so do not branch.
            if not unc:
                return True
            cb = choices & -choices
            return search(av, unc, used + (cb >> used), f)
        while choices:
            cb = choices & -choices
            choices ^= cb
            nu = used + (cb >> used)
            ci = cb.bit_length()
            old = F[ci]
            m = nb & ~old
            # The last choice may change av in place: no one reads it after.
            nav = av[:] if choices else av
            if nu == k:
                # Every colour in use: a neighbour may be left with one
                # colour (goes first) or none (the branch fails).
                f2 = f
                while m:
                    b = m & -m
                    m ^= b
                    u = b.bit_length()
                    x = nav[u] ^ cb
                    nav[u] = x
                    if not x & (x - 1):
                        if not x:
                            break
                        f2 |= b
                else:
                    F[ci] = old | nb
                    if search(nav, unc, nu, f2):
                        return True
                    F[ci] = old
            else:
                while m:
                    b = m & -m
                    m ^= b
                    nav[b.bit_length()] ^= cb
                F[ci] = old | nb
                if search(nav, unc, nu, f):
                    return True
                F[ci] = old
        return False

    K = LIM[k]
    return search([K ^ (a & Q) for a in adj], unc, q, 0)


def chromatic(n, adj):
    best = 1
    rest = LIM[n]
    deg = [a.bit_count() for a in adj]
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
        # Relabel: the clique first, then the rest by falling degree;
        # vertex i of the part is bit i-1 (index = bit_length).
        cm = 0
        for v in clique:
            cm |= 1 << v
        order = clique + [v for v in vs if not cm >> v & 1]
        P = [0] * (n + 1)
        bit = 1
        for v in order:
            P[v + 1] = bit
            bit <<= 1
        S = bit - 1
        sa = [0]
        half = size >> 1
        for v in order:
            if deg[v] > half:
                # Dense row: walk the few non-neighbours instead.
                m = comp & ~adj[v]
                x = 0
                while m:
                    b = m & -m
                    m ^= b
                    x |= P[b.bit_length()]
                sa.append(S ^ x)
            else:
                m = adj[v]
                x = 0
                while m:
                    b = m & -m
                    m ^= b
                    x |= P[b.bit_length()]
                sa.append(x)
        dg = [deg[v] for v in order[q:]] or [99]
        # k = best first: a part that fits in best colours changes nothing.
        k = max(q, best)
        while not colourable(sa, S, k, q, dg):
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

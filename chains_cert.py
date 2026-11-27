"""Certificate for dim_1 of all unbranched catacondensed hexagon chains.

Abstract chain graph for a word t_3 t_4 ... t_h over {'a', 'L', 'c'}:
  ring 0: edge (0,0)-(0,1); ring 1: path (1,0)-(1,1)-(1,2)-(1,3), (1,0)~(0,0), (1,3)~(0,1)  (benzene).
  ring k >= 2 attaches to an edge of the new path of ring k-1:
     'a': ((k-1,0),(k-1,1)),  'L': ((k-1,1),(k-1,2)),  'c': ((k-1,2),(k-1,3));
  new path (k,0)-(k,1)-(k,2)-(k,3) with (k,0)~x, (k,3)~y for the edge (x,y).
  Ring 2 is attached by 'L' without loss of generality (all edges of a hexagon are equivalent).
Every unbranched catacondensed chain with h hexagons arises from some word (helicenes included:
the graph is abstract, no planar embedding is imposed), and every word gives such a chain.

Transfer step j (j >= 1): decide the 4 bits of ring j; then ring j-1 is complete (ring j+1 attaches
to ring j only), so finalise ring j-1: compare each of its vertices x not in S with earlier finalised
vertices y not in S at distance <= 2 (Lemma 3.2 with r = 1) and count empty readings.
State before step j: bits of rings j-4..j-1. Final step h+1 finalises ring h.
"""
import itertools
import networkx as nx

TYPES = ("a", "L", "c")
EDGE = {"a": (0, 1), "L": (1, 2), "c": (2, 3)}


def build(word, upto=None):
    """word = types for rings 2..h (word[0] must be 'L'). Returns graph on rings 0..upto."""
    h = len(word) + 1
    upto = h if upto is None else upto
    G = nx.Graph()
    G.add_edge((0, 0), (0, 1))
    if upto >= 1:
        nx.add_path(G, [(1, i) for i in range(4)])
        G.add_edge((1, 0), (0, 0)); G.add_edge((1, 3), (0, 1))
    for k in range(2, upto + 1):
        i, j = EDGE[word[k - 2]]
        nx.add_path(G, [(k, i2) for i2 in range(4)])
        G.add_edge((k, 0), (k - 1, i)); G.add_edge((k, 3), (k - 1, j))
    return G


def ring_size(k):
    return 2 if k == 0 else 4


def signature(word, j):
    """Checks performed at step j (deciding ring j, finalising ring j-1), in relative labels
    (offset = j - ring, index). For j = h+1 no new ring exists."""
    h = len(word) + 1
    G = build(word, min(j, h))
    D = dict(nx.all_pairs_shortest_path_length(G, cutoff=2))
    rel = lambda v: (j - v[0], v[1])
    fin = [v for v in G if v[0] < j - 1]           # finalised before this step
    checks = []
    for x in [(j - 1, i) for i in range(ring_size(j - 1))]:
        bx = tuple(sorted((rel(v), d) for v, d in D[x].items() if d <= 1))
        partners = []
        for y in fin:
            if D[x].get(y, 9) <= 2:
                by = tuple(sorted((rel(v), d) for v, d in D[y].items() if d <= 1))
                partners.append((rel(y), by))
        for (o, _), _d in [(r, d) for r, d in bx] + [(r, d) for _, b in partners for r, d in b]:
            assert o <= 4, "window too small"
        checks.append((rel(x), bx, tuple(sorted(partners))))
        fin.append(x)
    new_ring = 0 if j > h else ring_size(j)
    return (new_ring, tuple(checks))


_cache = {}


def apply(V, sig):
    """V: dict (state, empties) -> cost, state = tuple of 4 ring patterns (rings j-4..j-1), each a
    tuple of bits or None. Returns the new dict after deciding ring j and checking ring j-1."""
    new_ring, checks = sig
    NV = {}
    choices = list(itertools.product((0, 1), repeat=new_ring)) if new_ring else [None]
    for (st, e), val in V.items():
        for ch in choices:
            key = (st, ch, sig)
            if key not in _cache:
                win = {0: ch}
                for o in range(1, 5):
                    win[o] = st[4 - o]
                def on(r):
                    o, i = r
                    p = win.get(o)
                    return p is not None and p[i] == 1
                ok, em = True, 0
                for (xr, bx, ps) in checks:
                    if on(xr):
                        continue
                    rx = frozenset((r, d) for r, d in bx if on(r))
                    if not rx:
                        em += 1
                    for (yr, by) in ps:
                        if not on(yr) and frozenset((r, d) for r, d in by if on(r)) == rx:
                            ok = False
                            break
                    if not ok:
                        break
                _cache[key] = (ok, em)
            ok, em = _cache[key]
            if not ok or e + em > 1:
                continue
            nst = st[1:] + (ch,)
            c = val + (sum(ch) if ch else 0)
            k2 = (nst, e + em)
            if c < NV.get(k2, float("inf")):
                NV[k2] = c
    return NV


def initial():
    # ring 0 is decided before step 1: state (None, None, None, bits of ring 0)
    return {((None, None, None, b), 0): sum(b) for b in itertools.product((0, 1), repeat=2)}


def dim1(word):
    h = len(word) + 1
    V = initial()
    for j in range(1, h + 2):
        V = apply(V, signature(word, j))
    return min(V.values())

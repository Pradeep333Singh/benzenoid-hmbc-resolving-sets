"""Exact dim_r of linear acenes L_h for all h by a column transfer (min-plus) method.

Ladder model: columns j = 0..2h, vertices (s, j), s in {0 (top u), 1 (bottom v)};
edges (s,j)-(s,j+1) and (0,j)-(1,j) for even j.
Distance: d((s,a),(t,b)) = |a-b| if s = t; |a-b|+1 if s != t and (a != b or a even); 3 if s != t and a = b odd.

Locality (reading d_r = min(d, r+1)): a landmark further than r from both x and y reads r+1 for both.
If d(x,y) > 2r, any landmark within r of x is further than r from y, so x, y are separated unless
neither has a landmark within distance r ("empty"). Hence S is r-resolving iff
  (a) pairs x, y not in S with d(x,y) <= 2r have different reading vectors, and
  (b) at most one vertex outside S is empty.
(Vertices in S read 0 at themselves and are separated from everything.)
Readings of a vertex in column k depend on columns k-r..k+r; pairs in (a) lie within 2r columns.
Processing columns left to right with a window of W = 4r columns suffices.
"""
import itertools
from functools import lru_cache

INF = float("inf")


def dist(x, y):
    (s, a), (t, b) = x, y
    if s == t:
        return abs(a - b)
    return abs(a - b) + 1 if (a != b or a % 2 == 0) else 3


def make(r):
    W = 4 * r + 1                  # columns kept in the state

    def cols(state):               # state: tuple of W entries, each None (absent column) or (bit_u, bit_v)
        return state

    def step(state, new, c):
        return _step(state, new, 2 * W + (c % 2))       # transitions depend only on column parity

    @lru_cache(maxsize=None)
    def _step(state, new, c):
        """state = columns c-W..c-1; new = column c (None or (bu,bv)). Returns (ok, empties) after
        finalising column k = c - r (its readings need columns k-r..k+r = c-2r..c)."""
        win = list(state[1:]) + [new]          # columns c-W+1..c
        base = c - W + 1
        def col(j):
            return win[j - base] if base <= j <= c else None
        def exists(v):
            return col(v[1]) is not None
        def inS(v):
            cj = col(v[1]); return cj is not None and cj[v[0]] == 1
        def reading(x):                        # tuple of readings from landmarks within distance r
            out = []
            for j in range(x[1] - r, x[1] + r + 1):
                for s in (0, 1):
                    v = (s, j)
                    if exists(v) and inS(v) and dist(v, x) <= r:
                        out.append((v, dist(v, x)))
            return frozenset(out)
        k = c - r
        if col(k) is None:
            return True, 0
        empties = 0
        for s in (0, 1):
            x = (s, k)
            if inS(x):
                continue
            rx = reading(x)
            if not rx:
                empties += 1
            # compare with y in columns k-2r..k (y earlier than x, or same column above)
            for j in range(k - 2 * r, k + 1):
                for t in (0, 1):
                    y = (t, j)
                    if (j, t) >= (k, s) or not exists(y) or inS(y) or dist(x, y) > 2 * r:
                        continue
                    if j - r < base:                 # y's readings need column j-r; must be in window
                        raise RuntimeError("window too small")
                    if reading(y) == rx:
                        return False, 0
        return True, empties

    return W, step


def solve_h(h, r):
    """Exact dim_r(L_h) by DP. Returns minimum size."""
    W, step = make(r)
    start = tuple([None] * W)
    V = {(start, 0): 0}
    last = 2 * h + 2 * r + 1               # absent columns after 2h flush remaining checks
    for c in range(0, last + 1):
        choices = [(0, 0), (0, 1), (1, 0), (1, 1)] if c <= 2 * h else [None]
        NV = {}
        for (st, e), val in V.items():
            for nw in choices:
                ok, em = step(st, nw, c)
                if not ok or e + em > 1:
                    continue
                key = (st[1:] + (nw,), e + em)
                cost = val + (sum(nw) if nw else 0)
                if cost < NV.get(key, INF):
                    NV[key] = cost
        V = NV
    return min(V.values())


def interior_vectors(r, upto):
    """V_c for the half-infinite ladder (columns 0, 1, 2, ...), keyed by (state, empties)."""
    W, step = make(r)
    V = {(tuple([None] * W), 0): 0}
    out = []
    for c in range(upto + 1):
        NV = {}
        for (st, e), val in V.items():
            for nw in [(0, 0), (0, 1), (1, 0), (1, 1)]:
                ok, em = step(st, nw, c)
                if not ok or e + em > 1:
                    continue
                key = (st[1:] + (nw,), e + em)
                cost = val + sum(nw)
                if cost < NV.get(key, INF):
                    NV[key] = cost
        V = NV
        out.append(V)
    return out

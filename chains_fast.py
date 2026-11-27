"""Vectorised ring-by-ring transfer for dim_1 of unbranched catacondensed chains (see chains_cert.py).

Window at step j: rings j-4..j, position (offset o = j - ring, index i) -> bit 4*o + i (20 bits).
State before step j: offsets 1..4, stored as s = W >> 4 (16 bits). After step j the new state is
W & 0xFFFF. V has shape (2, 65536): V[e, s] = least cost with e empty readings so far (e <= 1).
Valid for steps j >= 5 (all window rings have 4 vertices).
"""
import itertools
import numpy as np
from chains_cert import signature, initial, apply, TYPES

INF = np.int32(10 ** 6)
ALLW = np.arange(1 << 20, dtype=np.int64)
POP4 = np.array([bin(c).count("1") for c in range(16)], dtype=np.int32)


def bit(r):
    o, i = r
    return 1 << (4 * o + i)


def compile_sig(sig):
    """Return (valid mask over W, empties count over W) for a signature."""
    new_ring, checks = sig
    W = ALLW if new_ring else (ALLW[ALLW & 15 == 0])
    valid = np.ones(W.shape, bool)
    em = np.zeros(W.shape, np.int8)
    for xr, bx, ps in checks:
        xb = bit(xr)
        nx_ = sum(bit(r) for r, d in bx if d == 1)
        xout = (W & xb) == 0
        rx = W & nx_
        em += (xout & (rx == 0)).astype(np.int8)
        for yr, by in ps:
            yb = bit(yr)
            ny = sum(bit(r) for r, d in by if d == 1)
            same = xout & ((W & yb) == 0) & (rx == (W & ny))
            valid &= ~same
    return W, valid, em


_ops = {}


def op(ctx, final=False):
    """Compiled operator for context ctx = (t_{j-3}, t_{j-2}, t_{j-1}, t_j) (or 3 types if final)."""
    key = (tuple(ctx), final)
    if key not in _ops:
        sigs = set()
        for pad in (["L", "L", "L"], ["L", "a", "c"], ["L", "c", "a"]):
            w = pad + list(ctx)
            j = len(w) + 2 if final else len(w) + 1
            sigs.add(signature(w, j))
        assert len(sigs) == 1, ("operator depends on more than the context", ctx)
        _ops[key] = compile_sig(sigs.pop())
    return _ops[key]


def step(V, ctx):
    W, valid, em = op(ctx)
    s = W >> 4
    cost = POP4[W & 15]
    out = np.full((2, 1 << 16), INF, np.int32)
    for e in (0, 1):
        for de in (0, 1):
            m = valid & (em == de) if e + de <= 1 else None
            if m is None:
                continue
            c = np.where(m, V[e, s] + cost, INF).astype(np.int32)
            c = np.minimum(c, INF)
            # W = top<<16 | ns with ns = W & 0xFFFF: reshape (16, 65536) and minimise over top nibble
            c = c.reshape(16, 1 << 16).min(axis=0)
            out[e + de] = np.minimum(out[e + de], c)
    return out


def final_value(V, ctx3):
    W, valid, em = op(ctx3, final=True)
    s = W >> 4
    best = INF
    for e in (0, 1):
        m = valid & (e + em <= 1)
        if m.any():
            best = min(best, int(V[e, s][m].min()))
    return best


def to_array(Vd):
    """Convert a dict from chains_cert.apply (states over rings j-4..j-1, all of size 4) to array."""
    V = np.full((2, 1 << 16), INF, np.int32)
    for (st, e), val in Vd.items():
        s = 0
        for o in range(1, 5):            # offset o at the next step = st[4 - o]
            for i, b in enumerate(st[4 - o]):
                if b:
                    s |= 1 << (4 * (o - 1) + i)
        V[e, s] = min(V[e, s], val)
    return V


def prefix_vector(word5):
    """Exact V after step 5 for a word of types for rings 2..5 (word5[0] = 'L'), via the dict DP."""
    Vd = initial()
    for j in range(1, 6):
        Vd = apply(Vd, signature(word5, j))
    return to_array(Vd)


def dim1_fast(word):
    """dim_1 of the chain with types word (rings 2..h), h >= 5."""
    V = prefix_vector(word[:4])
    t = ["*", "*"] + list(word)            # t[k] = type of ring k (k >= 2)
    h = len(word) + 1
    for j in range(6, h + 1):
        V = step(V, (t[j - 3], t[j - 2], t[j - 1], t[j]))
    return final_value(V, (t[h - 2], t[h - 1], t[h]))

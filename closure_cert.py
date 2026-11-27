"""Closure certificate: dim_1 = floor(3h/2) + 1 for every unbranched catacondensed chain with h >= 5.

Node after step j: (t_{j-2}, t_{j-1}, t_j, j mod 2, V - floor(3j/2)). Start: all 27 words for rings 2..5.
Check at every node: final value of the normalised vector equals 1 (i.e. dim_1 = floor(3j/2) + 1 for the
chain ending here). Expand by each next type. If the set of nodes closes, every word of every length is
covered, because each word's sequence of normalised vectors is a walk in this finite graph.
"""
import itertools, hashlib, time, pickle, sys
import numpy as np
from chains_fast import prefix_vector, step, final_value, INF, TYPES

def norm(V, sub):
    W = V.astype(np.int64) - sub
    W[V >= INF] = INF
    return W.astype(np.int32)

def key(ctx3, par, V):
    return (ctx3, par, hashlib.sha1(V.tobytes()).hexdigest())

t0 = time.time()
frontier, seen, bad = [], {}, []
for w in itertools.product(TYPES, repeat=3):
    word = ["L"] + list(w)                      # types of rings 2..5
    V = norm(prefix_vector(word), 3 * 5 // 2)
    ctx3 = tuple(word[1:4])                     # t_3, t_4, t_5
    k = key(ctx3, 1, V)
    if k not in seen:
        seen[k] = True; frontier.append((ctx3, 1, V, 5))
print(f"start nodes: {len(frontier)} ({time.time()-t0:.0f}s)", flush=True)

expanded = 0
while frontier:
    ctx3, par, V, j = frontier.pop()
    fv = final_value(V, ctx3)
    if fv != 1:
        bad.append((ctx3, par, j, fv)); print("FINAL VALUE != 1:", ctx3, par, j, fv, flush=True)
    for t in TYPES:
        inc = 2 if par == 1 else 1              # floor(3(j+1)/2) - floor(3j/2)
        V2 = norm(step(V, ctx3 + (t,)), inc)
        c2 = ctx3[1:] + (t,)
        k = key(c2, 1 - par, V2)
        if k not in seen:
            seen[k] = True; frontier.append((c2, 1 - par, V2, j + 1))
    expanded += 1
    if expanded % 25 == 0:
        print(f"expanded {expanded}, nodes {len(seen)}, frontier {len(frontier)}, max depth j {max([f[3] for f in frontier], default=j)}, {time.time()-t0:.0f}s", flush=True)
    if len(seen) > 20000:
        print("node cap reached; no closure yet", flush=True); break
print(f"DONE: nodes {len(seen)}, expanded {expanded}, final-value failures {len(bad)}, closed={not frontier}, {time.time()-t0:.0f}s", flush=True)

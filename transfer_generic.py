"""Generic transfer (min-plus) method for dim_r of a graph given a vertex order of small bandwidth.

Uses Lemma 3.2 (locality): S is r-resolving iff (a) x, y not in S with d(x, y) <= 2r have different
readings from landmarks within distance r, and (b) at most one vertex outside S has no landmark within r.

Vertices are decided in the given order 0..n-1. Vertex x is 'finalised' at time f(x) = max index of its
r-ball; then x is compared with every earlier-finalised y with d(x, y) <= 2r. The state is the landmark
bits of the last K decided vertices, K computed so that every check only reads bits inside the window.
Transitions are cached by a translation-invariant signature of the checks done at that time, so two
times with the same local structure share the same operator (this is what makes the shift certificate
meaningful).
"""
import networkx as nx

INF = float("inf")


def prepare(G, order, r):
    idx = {v: i for i, v in enumerate(order)}
    n = len(order)
    D = dict(nx.all_pairs_shortest_path_length(G, cutoff=2 * r))
    ball = {x: [v for v, d in D[x].items() if d <= r] for x in order}
    fin = {x: max(idx[v] for v in ball[x]) for x in order}
    by_t = {t: [] for t in range(n)}
    for x in order:
        by_t[fin[x]].append(x)
    sigs, K = [], 1
    done = []
    for t in range(n):
        checks = []
        for x in sorted(by_t[t], key=idx.get):
            bx = tuple(sorted((t - idx[v], D[x][v]) for v in ball[x]))
            partners = []
            for y in done:
                if D[x].get(y, 99) <= 2 * r:
                    by = tuple(sorted((t - idx[v], D[y][v]) for v in ball[y]))
                    partners.append((t - idx[y], by))
            checks.append((t - idx[x], bx, tuple(sorted(partners))))
            done.append(x)
            for (_, b, ps) in [checks[-1]]:
                offs = [o for o, _ in b] + [o for _, bb in ps for o, _ in bb] + [o for o, _ in ps]
                K = max(K, max(offs) + 1)
        sigs.append(tuple(checks))
    return sigs, K


def run(sigs, K, keep=False):
    cache = {}

    def trans(state, bit, sig):
        key = (state, bit, sig)
        if key in cache:
            return cache[key]
        win = state + (bit,)                 # win[-1-o] is the vertex at offset o (0 = current)
        on = lambda o: o < len(win) and win[-1 - o] == 1
        empt, ok = 0, True
        for (xo, bx, ps) in sig:
            if on(xo):
                continue
            rx = frozenset((o, d) for o, d in bx if on(o))
            if not rx:
                empt += 1
            for (yo, by) in ps:
                if on(yo):
                    continue
                if frozenset((o, d) for o, d in by if on(o)) == rx:
                    ok = False
                    break
            if not ok:
                break
        cache[key] = (ok, empt)
        return cache[key]

    V = {((0,) * (K - 1), 0): 0}
    hist = []
    for sig in sigs:
        NV = {}
        for (st, e), val in V.items():
            for bit in (0, 1):
                ok, em = trans(st, bit, sig)
                if not ok or e + em > 1:
                    continue
                key = ((st + (bit,))[1:], e + em)
                c = val + bit
                if c < NV.get(key, INF):
                    NV[key] = c
        V = NV
        if keep:
            hist.append(V)
    return (min(V.values()) if V else INF), hist

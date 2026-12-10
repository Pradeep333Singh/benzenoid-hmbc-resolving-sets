"""Figure 1 of Paper 7: (a) acene L_6 with the unseparable HMBC pairs; (b) W_17 with a minimum
1-resolving set of 27 vertices (SAT), and a check that no set of 26 exists.
Requires: networkx, python-sat, matplotlib. Output: fig_chains.pdf next to this script."""
import itertools, math
from pathlib import Path
import networkx as nx
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver

DIRS = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]

def realise(word, turn=1):
    """Hexagon cells (axial coordinates) of the chain with word t_2..t_h over {a, L, c}."""
    cells, d = [(0, 0), (1, 0)], 0
    for x in word[1:]:
        d = (d + {"L": 0, "a": turn, "c": -turn}[x]) % 6
        q, r = cells[-1]
        c = (q + DIRS[d][0], r + DIRS[d][1])
        if c in cells:
            return None
        cells.append(c)
    return cells

def hexgraph(cells):
    pos, G = {}, nx.Graph()
    for q, r in cells:
        cx, cy = math.sqrt(3) * (q + r / 2), 1.5 * r
        ring = []
        for k in range(6):
            a = math.radians(30 + 60 * k)
            key = (round(cx + math.cos(a), 3), round(cy + math.sin(a), 3))
            pos.setdefault(key, len(pos))
            ring.append(pos[key])
        for k in range(6):
            G.add_edge(ring[k], ring[(k + 1) % 6])
    return G, {v: k for k, v in pos.items()}

def resolving_set(G, k):
    nodes = sorted(G); var = {v: i + 1 for i, v in enumerate(nodes)}
    D = dict(nx.all_pairs_shortest_path_length(G)); rd = lambda s, x: min(D[s][x], 2)
    cl = [[var[s] for s in nodes if rd(s, x) != rd(s, y)] for x, y in itertools.combinations(nodes, 2)]
    card = CardEnc.atmost(list(var.values()), bound=k, top_id=len(nodes), encoding=EncType.seqcounter)
    with Solver(name="cadical153", bootstrap_with=cl + card.clauses) as s:
        if not s.solve():
            return None
        m = s.get_model()
        return [v for v in nodes if m[var[v] - 1] > 0]

# W_17
word = list("LLcLLcLLcLLcLLcL")
Gw, xyw = hexgraph(realise(word))
assert Gw.number_of_nodes() == 70
assert resolving_set(Gw, 26) is None
S = set(resolving_set(Gw, 27))
D = dict(nx.all_pairs_shortest_path_length(Gw))
assert len({tuple(min(D[s][x], 2) for s in sorted(S)) for x in Gw}) == 70
print("W_17: no 1-resolving set of size 26; found one of size", len(S))

# L_6 ladder
h, s3 = 6, math.sqrt(3) / 2
P = {}
for j in range(2 * h + 1):
    x, yt = (j - 1) * s3, (1.0 if j % 2 else 0.5)
    P[("u", j)], P[("v", j)] = (x, yt), (x, -yt)
E = [(("u", j), ("u", j + 1)) for j in range(2 * h)] + [(("v", j), ("v", j + 1)) for j in range(2 * h)] \
    + [(("u", 2 * i), ("v", 2 * i)) for i in range(h + 1)]
fusion = {(r, 2 * i) for r in "uv" for i in range(1, h)}

FOC, PAIR = "#1f5fa8", "#d9822b"
plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "legend.fontsize": 7, "pdf.fonttype": 42})
fig = plt.figure(figsize=(6.3, 4.6))
gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.7], width_ratios=[1.25, 1], hspace=0.2, wspace=0.05)
ax = fig.add_subplot(gs[0, :]); ax.axis("off")
for a, b in E:
    ax.plot(*zip(P[a], P[b]), color="0.35", lw=1.0, zorder=1)
for i in range(2, h - 1):
    x, _ = P[("u", 2 * i)]
    ax.add_patch(plt.Rectangle((x - 0.2, -0.64), 0.4, 1.28, fc="none", ec=PAIR, lw=1.4, ls="--", zorder=0))
for v, (x, y) in P.items():
    ax.scatter(x, y, s=30, fc="white" if v in fusion else FOC, ec="0.2" if v in fusion else FOC, lw=1, zorder=3)
    ax.text(x, y + (0.36 if v[0] == "u" else -0.36), f"${v[0]}_{{{v[1]}}}$", ha="center", va="center", fontsize=7)
ax.set_aspect("equal"); ax.set_ylim(-1.5, 1.5)
ax.set_title(r"$\mathbf{a}$  Acene $L_6$: HMBC readings leave $\{u_{2i},v_{2i}\}$, $2\leq i\leq h-2$, unseparated", loc="left")
bx = fig.add_subplot(gs[1, 0]); bx.axis("off")
for a, b in Gw.edges():
    bx.plot(*zip(xyw[a], xyw[b]), color="0.35", lw=1.0, zorder=1)
for v, (x, y) in xyw.items():
    bx.scatter(x, y, s=26, fc=FOC if v in S else "white", ec=FOC if v in S else "0.2", lw=1, zorder=3)
bx.set_aspect("equal")
bx.set_title(r"$\mathbf{b}$  $W_{17}$ needs 27 landmarks, one more than $\lfloor 3h/2\rfloor+1$", loc="left")
lx = fig.add_subplot(gs[1, 1]); lx.axis("off")
lx.legend(handles=[
    Line2D([], [], ls="", marker="o", mfc=FOC, mec=FOC, ms=6, label="(a) protonated carbon = HMBC landmark\n(b) landmark of a minimum 1-resolving set"),
    Line2D([], [], ls="", marker="o", mfc="white", mec="0.2", ms=6, label="(a) fusion carbon; (b) other carbon"),
    plt.Rectangle((0, 0), 1, 1, fc="none", ec=PAIR, ls="--", lw=1.4, label="(a) pair with equal readings")],
    loc="center left", frameon=False, handlelength=1.2, labelspacing=1.0)
lx.text(0, 0.18, "$W_{17}$ = LLcLLcLLcLLcLLcL\n70 carbons; no 26-vertex set exists", transform=lx.transAxes, fontsize=7, va="top")
out = Path(__file__).with_name("fig_chains.pdf")
fig.savefig(out, bbox_inches="tight")
print("saved", out)

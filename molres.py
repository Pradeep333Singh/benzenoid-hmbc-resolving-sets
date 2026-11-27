"""Paper 7 pilot: resolving sets of molecular graphs under limited-range observation.

Observation models (d = bond distance in the hydrogen-suppressed graph):
  classical : reading d
  trunc_r   : reading min(d, r+1)                     (k-truncated metric dimension)
  hmbc23    : reading 0 if d=0, 'near' if d in {1,2}, 'far' if d>=3
              landmarks restricted to carbons bearing >=1 H, targets = carbons.
              (H on carbon c: H-to-x path has d(c,x)+1 bonds, so 2J,3J <=> d in {1,2};
               d = 0 is the directly bonded carbon seen in HSQC.)
  hmbc234   : as hmbc23 with 4J allowed: 'near' if d in {1,2,3}
Optional 'orbits=True': only pairs of targets in different symmetry classes must be separated.

A set S of candidate landmarks resolves if every required pair {x,y} has some s in S with
obs(d(s,x)) != obs(d(s,y)). Minimum |S| is found by a 0-1 integer program (scipy/HiGHS).
"""
import itertools
import numpy as np
import networkx as nx
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix


def obs_fn(model, r=None):
    if model == "classical":
        return lambda d: d
    if model == "trunc":
        return lambda d: min(d, r + 1)
    if model == "hmbc23":
        return lambda d: 0 if d == 0 else (1 if d <= 2 else 2)
    if model == "hmbc234":
        return lambda d: 0 if d == 0 else (1 if d <= 3 else 2)
    raise ValueError(model)


def min_resolving(G, obs, candidates=None, targets=None, classes=None, time_limit=60):
    """Return (size, set, status, n_unresolvable_pairs).
    status: 'optimal', 'infeasible' (some required pair separated by no candidate), or solver message."""
    nodes = list(G.nodes())
    candidates = list(candidates) if candidates is not None else nodes
    targets = list(targets) if targets is not None else nodes
    D = dict(nx.all_pairs_shortest_path_length(G))
    pairs = [(x, y) for x, y in itertools.combinations(targets, 2)
             if classes is None or classes[x] != classes[y]]
    idx = {c: i for i, c in enumerate(candidates)}
    A = lil_matrix((len(pairs), len(candidates)), dtype=np.int8)
    bad = 0
    for p, (x, y) in enumerate(pairs):
        hit = False
        for c in candidates:
            if obs(D[c][x]) != obs(D[c][y]):
                A[p, idx[c]] = 1
                hit = True
        if not hit:
            bad += 1
    if bad:
        return None, None, "infeasible", bad
    if not pairs:
        return 0, [], "optimal", 0
    res = milp(c=np.ones(len(candidates)),
               constraints=LinearConstraint(A.tocsr(), lb=1, ub=np.inf),
               integrality=np.ones(len(candidates)), bounds=Bounds(0, 1),
               options={"time_limit": time_limit})
    if res.status != 0:
        return None, None, res.message, 0
    S = [candidates[i] for i in range(len(candidates)) if res.x[i] > 0.5]
    # independent re-check of the returned set
    for x, y in pairs:
        assert any(obs(D[s][x]) != obs(D[s][y]) for s in S), "check failed"
    return len(S), S, "optimal", 0

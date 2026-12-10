# Range-limited resolving sets of benzenoid graphs and HMBC identifiability

Code for the computer-assisted results in the manuscript "Range-limited resolving sets of benzenoid graphs and a graph model of HMBC identifiability" by Pradeep Singh.

## Requirements

Python 3.10 or later, with `numpy`, `scipy`, `networkx`, `python-sat` and `rdkit`:

```
pip install -r requirements.txt
```

## Files

| File | Purpose |
|---|---|
| `molres.py` | Minimum resolving sets under the observation models (classical, truncated, HMBC-type) by a 0-1 integer program (SciPy/HiGHS) |
| `molecules.py` | Molecular graphs from SMILES (hydrogen-suppressed) and parametric benzenoids (acenes, phenacenes) |
| `chains_cert.py` | Abstract unbranched catacondensed chains from words over {a, L, c}; ring signatures |
| `chains_fast.py` | Vectorised ring-by-ring (min-plus) transfer for dim_1 of these chains |
| `ring_certs.py` | Certificates V_8 = V_6 + 3 for acenes and phenacenes, giving dim_1 = floor(3h/2) + 1 |
| `closure_cert.py` | Closure search over all unbranched catacondensed chains |
| `wh_period15_cert.py` | Certificate V_25 = V_10 + 23 for the (LLc)-periodic family W_h, giving dim_1(W_h) = ceil(23h/15) |
| `sat_search.py`, `sat_check_wh.py` | Independent SAT checks (PySAT) of individual values, including W_17 |
| `transfer_acenes.py` | Exact dim_r of linear acenes for all h by a column transfer method |
| `transfer_generic.py` | Generic transfer method for dim_r of a graph with a small-bandwidth vertex order |
| `ihmbc_table.py` | i-HMBC values for acenes, phenacenes and the named PAHs and drug molecules |
| `make_figure1.py` | Draws Figure 1 (acene L_6 with the unseparable HMBC pairs; W_17 with a minimum 27-vertex 1-resolving set) and re-checks by SAT that no 26-vertex set exists; needs `matplotlib` |

Run each script from this folder, for example `python ring_certs.py`.

## Citation

P. Singh, Range-limited resolving sets of benzenoid graphs and a graph model of HMBC identifiability, manuscript submitted to Discrete Applied Mathematics (2026).

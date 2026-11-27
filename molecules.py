"""Molecular graphs for the pilot: RDKit SMILES (hydrogen-suppressed) and parametric benzenoids."""
import math
import networkx as nx
from rdkit import Chem


def from_smiles(smi):
    m = Chem.MolFromSmiles(smi)
    G = nx.Graph()
    for a in m.GetAtoms():
        G.add_node(a.GetIdx(), el=a.GetSymbol(), nH=a.GetTotalNumHs())
    for b in m.GetBonds():
        G.add_edge(b.GetBeginAtomIdx(), b.GetEndAtomIdx())
    # symmetry classes of atoms (graph automorphism classes with atom labels)
    ranks = list(Chem.CanonicalRankAtoms(m, breakTies=False))
    cls = {i: ranks[i] for i in range(m.GetNumAtoms())}
    return G, cls


def benzenoid(cells):
    """Benzenoid graph from hexagon cells in axial coordinates (q, r). Carbons of degree 2 carry one H."""
    pos = {}
    G = nx.Graph()
    for (q, r) in cells:
        cx, cy = math.sqrt(3) * (q + r / 2), 1.5 * r
        ring = []
        for k in range(6):
            a = math.radians(30 + 60 * k)
            key = (round(cx + math.cos(a), 3), round(cy + math.sin(a), 3))
            pos.setdefault(key, len(pos))
            ring.append(pos[key])
        for k in range(6):
            G.add_edge(ring[k], ring[(k + 1) % 6])
    for v in G.nodes():
        G.nodes[v]["el"] = "C"
        G.nodes[v]["nH"] = 1 if G.degree(v) == 2 else 0
    return G


def acene(h):          # linear: naphthalene h=2, anthracene h=3, ...
    return benzenoid([(i, 0) for i in range(h)])


def phenacene(h):      # zigzag: phenanthrene h=3, chrysene h=4, ...
    cells, q, r = [(0, 0)], 0, 0
    for i in range(1, h):
        if i % 2:
            q += 1
        else:
            r += 1
            q -= 0
        cells.append((q, r))
    return benzenoid(cells)


DRUGS = {   # SMILES written from the structures; [CHECK] against PubChem before use in the paper
    "salicylic acid": "OC(=O)c1ccccc1O",
    "aspirin": "CC(=O)Oc1ccccc1C(=O)O",
    "paracetamol": "CC(=O)Nc1ccc(O)cc1",
    "ibuprofen": "CC(C)Cc1ccc(cc1)C(C)C(=O)O",
    "lidocaine": "CCN(CC)CC(=O)Nc1c(C)cccc1C",
    "diazepam": "CN1C(=O)CN=C(c2ccccc2)c2cc(Cl)ccc12",
    "caffeine": "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
}
PAHS = {    # named PAHs as SMILES, [CHECK]
    "benzene": "c1ccccc1",
    "naphthalene": "c1ccc2ccccc2c1",
    "anthracene": "c1ccc2cc3ccccc3cc2c1",
    "phenanthrene": "c1ccc2c(c1)ccc1ccccc12",
    "pyrene": "c1cc2ccc3cccc4ccc(c1)c2c34",
    "triphenylene": "c1ccc2c(c1)c1ccccc1c1ccccc21",
    "coronene": "c1cc2ccc3ccc4ccc5ccc6ccc1c1c2c3c4c5c61",
}

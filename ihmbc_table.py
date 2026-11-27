from molres import min_resolving
from molecules import from_smiles, DRUGS, PAHS, acene, phenacene
obs = lambda d: 0 if d == 0 else (d if d <= 2 else 3)          # i-HMBC: 2J and 3J distinguished
def run(G, cls=None):
    C=[v for v in G if G.nodes[v]["el"]=="C"]; P=[v for v in C if G.nodes[v]["nH"]>0]
    s,_,st,bad=min_resolving(G,obs,P,C,cls); return s if st=="optimal" else f"inf({bad})"
print("acenes h=1..14:   ", [run(acene(h)) for h in range(1,15)])
print("phenacenes h=1..14:", [run(phenacene(h)) for h in range(1,15)])
for n,s in {**PAHS,**DRUGS}.items():
    G,cls=from_smiles(s); print(f"{n:15s} i-HMBC {run(G)}  orbit {run(G,cls)}")

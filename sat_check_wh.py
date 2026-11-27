import itertools, networkx as nx
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver
from chains_cert import build
def atmost(G,k):
    nodes=sorted(G); var={v:i+1 for i,v in enumerate(nodes)}
    D=dict(nx.all_pairs_shortest_path_length(G)); rd=lambda s,x: min(D[s][x],2)
    cl=[[var[s] for s in nodes if rd(s,x)!=rd(s,y)] for x,y in itertools.combinations(nodes,2)]
    card=CardEnc.atmost(list(var.values()),bound=k,top_id=len(nodes),encoding=EncType.seqcounter)
    with Solver(name="cadical153",bootstrap_with=cl+card.clauses) as s: return s.solve()
for h in (13,15,16,17,19,20,23,25):
    w=[("L","L","c")[i%3] for i in range(h-1)]; G=build(w); f=-(-23*h//15)
    print(h, "ceil(23h/15)=",f, "SAT: <=f", atmost(G,f), " <=f-1", atmost(G,f-1), flush=True)

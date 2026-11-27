import itertools, time, networkx as nx, sys
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver
from chains_cert import build
def dim1_at_most(G,k):
    nodes=sorted(G); var={v:i+1 for i,v in enumerate(nodes)}
    D=dict(nx.all_pairs_shortest_path_length(G)); rd=lambda s,x: min(D[s][x],2)
    cl=[[var[s] for s in nodes if rd(s,x)!=rd(s,y)] for x,y in itertools.combinations(nodes,2)]
    card=CardEnc.atmost(list(var.values()),bound=k,top_id=len(nodes),encoding=EncType.seqcounter)
    with Solver(name="cadical153",bootstrap_with=cl+card.clauses) as s: return s.solve()
# sanity: acenes and phenacenes satisfy the formula exactly
for h in (8,13,17):
    for w in (["L"]*(h-1), ["L"]+[("a","c")[i%2] for i in range(h-2)]):
        G=build(w); f=3*h//2+1
        assert dim1_at_most(G,f) and not dim1_at_most(G,f-1), (h,w)
print("SAT sanity: acenes/phenacenes h=8,13,17 give floor(3h/2)+1",flush=True)
import warnings; warnings.filterwarnings('ignore')
seen={}
for h in range(3,int(sys.argv[1])+1):
    t=time.time(); n=0; cex=[]; below=[]
    for tail in itertools.product("aLc",repeat=h-2):
        w=["L"]+list(tail)
        G=build(w); c=nx.weisfeiler_lehman_graph_hash(G)
        if any(nx.is_isomorphic(G,H) for H in seen.get(c,[])): continue
        seen.setdefault(c,[]).append(G); n+=1; f=3*h//2+1
        if not dim1_at_most(G,f): cex.append("".join(w))
        elif dim1_at_most(G,f-1): below.append("".join(w))
    print(f"h={h}: {n} distinct chains (WL hash), above formula: {len(cex)} {cex[:3]}, below formula: {len(below)} {below[:3]}, {time.time()-t:.0f}s",flush=True)
import itertools, time, networkx as nx
from pysat.card import CardEnc, EncType
from pysat.formula import CNF
from pysat.solvers import Solver
from chains_cert import build
G=build(list("LLcLLcLLcLLcLLcL")); nodes=sorted(G); var={v:i+1 for i,v in enumerate(nodes)}
D=dict(nx.all_pairs_shortest_path_length(G)); rd=lambda s,x: min(D[s][x],2)
cnf=CNF()
for x,y in itertools.combinations(nodes,2):            # definition: every pair separated by some landmark
    cnf.append([var[s] for s in nodes if rd(s,x)!=rd(s,y)])
def solve(k):
    card=CardEnc.atmost([var[v] for v in nodes],bound=k,top_id=len(nodes),encoding=EncType.seqcounter)
    with Solver(name="cadical153",bootstrap_with=cnf.clauses+card.clauses) as s:
        t=time.time(); r=s.solve(); m=s.get_model() if r else None
        return r, m, time.time()-t
r,m,t=solve(27); S={v for v in nodes if m[var[v]-1]>0}
print("k=27 satisfiable:",r,f"{t:.1f}s")
# independent re-check of the 27-set
ok=all(any(rd(s,x)!=rd(s,y) for s in S) for x,y in itertools.combinations(nodes,2)); print("27-set verified directly:",ok,len(S))
r,_,t=solve(26); print("k=26 satisfiable:",r,f"{t:.1f}s",flush=True)
import itertools, time, networkx as nx, sys
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver
from chains_cert import build
def dim1_at_most(G,k):
    nodes=sorted(G); var={v:i+1 for i,v in enumerate(nodes)}
    D=dict(nx.all_pairs_shortest_path_length(G)); rd=lambda s,x: min(D[s][x],2)
    cl=[[var[s] for s in nodes if rd(s,x)!=rd(s,y)] for x,y in itertools.combinations(nodes,2)]
    card=CardEnc.atmost(list(var.values()),bound=k,top_id=len(nodes),encoding=EncType.seqcounter)
    with Solver(name="cadical153",bootstrap_with=cl+card.clauses) as s: return s.solve()
# sanity: acenes and phenacenes satisfy the formula exactly
for h in (8,13,17):
    for w in (["L"]*(h-1), ["L"]+[("a","c")[i%2] for i in range(h-2)]):
        G=build(w); f=3*h//2+1
        assert dim1_at_most(G,f) and not dim1_at_most(G,f-1), (h,w)
print("SAT sanity: acenes/phenacenes h=8,13,17 give floor(3h/2)+1",flush=True)
import warnings; warnings.filterwarnings('ignore')
seen={}
for h in range(int(sys.argv[1]),int(sys.argv[2])+1):
    t=time.time(); n=0; cex=[]; below=[]
    for tail in itertools.product("aLc",repeat=h-2):
        w=["L"]+list(tail)
        G=build(w); c=nx.weisfeiler_lehman_graph_hash(G)
        if any(nx.is_isomorphic(G,H) for H in seen.get(c,[])): continue
        seen.setdefault(c,[]).append(G); n+=1; f=3*h//2+1
        if not dim1_at_most(G,f): cex.append("".join(w))
        elif dim1_at_most(G,f-1): below.append("".join(w))
    print(f"h={h}: {n} distinct chains (WL hash), above formula: {len(cex)} {cex[:3]}, below formula: {len(below)} {below[:3]}, {time.time()-t:.0f}s",flush=True)

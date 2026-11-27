"""Ring-framework certificates: acene (word L L L ...) and phenacene (L a c a c ...).
Operator at step j depends only on (t_{j-3},...,t_j) (asserted in chains_fast.op), so for these words the
operators are periodic with period 1 (acene) or 2 (phenacene) from j = 6 on. A shift V_{j+p} = V_j + a with
equal supports therefore propagates to all later j (min-plus operators commute with adding constants), and
the final map is the same for j and j + p."""
import numpy as np, networkx as nx
from chains_fast import prefix_vector, step, final_value, INF
from chains_cert import build
from molecules import acene, phenacene
def run(word, upto):
    t=['*','*']+word; V=prefix_vector(word[:4]); hist={5:V}
    for j in range(6,upto+1):
        V=step(V,(t[j-3],t[j-2],t[j-1],t[j])); hist[j]=V
    return t,hist
for name, gen, p, fam in (("acene", lambda n:["L"]*n, 2, acene), ("phenacene", lambda n:["L"]+[("a","c")[i%2] for i in range(n)], 2, phenacene)):
    w=gen(40); assert nx.is_isomorphic(build(w[:9]), fam(10)), name     # word really is this family
    t,H=run(w,30)
    for j in range(6,26):
        A,B=H[j],H[j+p]; fa,fb=A<INF,B<INF
        if (fa==fb).all():
            d=np.unique(B[fa].astype(np.int64)-A[fa])
            if len(d)==1:
                print(f"{name}: V_{j+p} = V_{j} + {d[0]} (supports equal, {int(fa.sum())} finite entries)"); break
    vals=[final_value(H[j],(t[j-2],t[j-1],t[j])) for j in range(5,15)]
    print("  dim_1 for h=5..14:",vals,"formula:",[3*h//2+1 for h in range(5,15)])

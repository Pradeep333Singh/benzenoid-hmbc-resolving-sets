import numpy as np
from chains_fast import prefix_vector, step, final_value, INF
pat=("L","L","c")
for ph in range(3):
    w=[pat[(i+ph)%3] for i in range(120)]
    if w[0]!="L": w=["L"]+w                      # t_2 must be L
    t=["*","*"]+w; V=prefix_vector(w[:4]); H={5:V}
    for j in range(6,80): V=step(V,(t[j-3],t[j-2],t[j-1],t[j])); H[j]=V
    cert=None
    for j in range(6,64):
        A,B=H[j],H[j+15]; fa,fb=A<INF,B<INF
        if (fa==fb).all():
            d=np.unique(B[fa].astype(np.int64)-A[fa])
            if len(d)==1: cert=(j,int(d[0])); break
    vals={h:final_value(H[h],(t[h-2],t[h-1],t[h])) for h in range(5,80)}
    dev={h:vals[h]-(-(-23*h//15)) for h in vals}
    print("word starts", "".join(w[:12]), "| certificate V_{j+15}=V_j+a at (j,a) =",cert)
    print("   h mod 15 -> dim1 - ceil(23h/15) (h=20..79):", sorted({(h%15,dev[h]) for h in vals if h>=20}))
    print("   h=5..19:", [(h,vals[h],vals[h]-(3*h//2+1)) for h in range(5,20)])

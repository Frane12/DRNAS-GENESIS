"""Exact triple-product differentiation of previously reconstructed material jets.
Consumes EVENTJET JSON only, no FFT and no new trajectory.
"""
import json,sys,math
from pathlib import Path
import numpy as np
from nemesis_material_event_timejets import Jet,dot,hh,dhv,Kmul,event_jet
def terms(data):
    ds=[{k:np.asarray(v,dtype=float) if isinstance(v,list) else v for k,v in d.items()} for d in data]
    U=[Jet([d["U"],d["a"],d["a1"]/2]) for d in ds]
    X=[Jet([d["x"],d["U"],d["a"]/2]) for d in ds]
    AP=[Jet([d["ap"],d["ap1"],d["ap2"]/2]) for d in ds]
    dx=X[0]-X[1];r=dot(dx,dx).sqrt();n=dx/r
    L=Jet([(np.eye(3)*.25 if i==0 else np.zeros((3,3)))+3*sum(np.outer(n.c[j],n.c[i-j]) for j in range(i+1)) for i in range(3)])
    A=dhv(U[0],AP[0])-dhv(U[1],AP[1]);B=U[0]-U[1];C=hh(U[0])-hh(U[1]);D=AP[0]-AP[1]
    def der(j,x):return x.c[j]*math.factorial(j)
    def trip(a,b):
        def t(i,j,k,m):return float(m*der(i,a)@der(j,L)@der(k,b))
        return {"A2_L_B":t(2,0,0,1),"A_L2_B":t(0,2,0,1),"A_L_B2":t(0,0,2,1),
                "2A1_L1_B":t(1,1,0,2),"2A1_L_B1":t(1,0,1,2),"2A_L1_B1":t(0,1,1,2)}
    s1=trip(A,B);s2=trip(C,D);f2=math.fsum([*s1.values(),*s2.values()])
    # Independent exact scalar axial factor; compare only if axes remain invariant to roundoff.
    uu,vv=[Jet([d.c[i,0] for i in range(3)]) for d in U]
    pa,pb=[Jet([d.c[i,0] for i in range(3)]) for d in AP]
    M=uu+vv;g=vv-uu;q=-g;DD=(uu+1)*(vv+1)
    CC=4*(M-1)*DD*DD+(M+2)*(M+2);NN=2*g*(2*DD*DD-M-2)
    fac=3.25*q/(2*DD*DD)*(CC*(pa-pb)-NN*(pa+pb)*.5)
    facjet=[float(fac.c[i]*math.factorial(i)) for i in range(3)]
    direct=event_jet(ds,2,"rawPressure")
    return {"terms1":s1,"terms2":s2,"sum1":math.fsum(s1.values()),"sum2":math.fsum(s2.values()),"sum12":f2,"direct_f_f1_f2":direct,"triple_product_sum_error":f2-direct[2],"scalar_factor_f_f1_f2":facjet,"scalar_factor_errors":[x-y for x,y in zip(facjet,direct)],"L1_norm":float(np.linalg.norm(L.c[1])),"L2_norm":float(np.linalg.norm(2*L.c[2])),"axis_residual":float(max(np.max(abs(d[k][1:])) for d in ds for k in ("x","U","a","a1","ap","ap1","ap2")))}
if __name__=="__main__":
    row=json.loads(Path(sys.argv[1]).read_text())
    assert row["event"]=="rawPressure" and row["order"]==2
    res=dict(t=row["t"],n=row["n"],field_sha=row["field_sha"],**terms(row["data"]))
    print("TWELVE_TERMS",json.dumps(res,allow_nan=False),flush=True)
    Path(sys.argv[2] if len(sys.argv)>2 else "twelve_terms.json").write_text(json.dumps(res,indent=2))

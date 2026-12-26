"""Read-only exact material Leibniz contractions from archived higher-jet JSON.
No Fourier recomputation. Taylor coefficients converted to raw derivatives.
"""
import argparse,json,math
from pathlib import Path
import numpy as np
def sym(a):return (a+a.T)/2
def skew(a):return (a-a.T)/2
def tf(a):return a-np.trace(a)*np.eye(3)/3
def dot(a,b):return float(np.sum(a*b))
def raw(a):return np.array([math.factorial(i)*np.array(v) for i,v in enumerate(a)])
def audit(d):
    A,B=d["endpoints"]
    GA,GB=raw(A["G"]),raw(B["G"]);T=GA-GB
    Y=np.array([tf(v) for v in raw(A["Hp"])-raw(B["Hp"])])
    L=raw(A["LapG"])-raw(B["LapG"]);nu=d["nu"]
    SA,SB=np.array([sym(g) for g in GA]),np.array([sym(g) for g in GB])
    WA,WB=np.array([skew(g) for g in GA]),np.array([skew(g) for g in GB])
    out=[]
    for n in [2,3]:
      pressure=[];viscosity=[];nonlin=[];split={"strain_strain":0.,"rotation_rotation":0.,"strain_rotation":0.,"rotation_strain":0.}
      for j in range(n+1):
        m=n-j;bc=math.comb(n,j)
        pressure.append(-bc*dot(sym(T[j]),Y[m]))
        viscosity.append(nu*bc*dot(T[j],L[m]))
        rows=[]
        for k in range(m+1):
            c=-bc*math.comb(m,k)
            pairs=[("strain_strain",SA,SA,SB,SB),("rotation_rotation",WA,WA,WB,WB),("strain_rotation",SA,WA,SB,WB),("rotation_strain",WA,SA,WB,SB)]
            pieces={name:c*dot(T[j],A1[k]@A2[m-k]-B1[k]@B2[m-k]) for name,A1,A2,B1,B2 in pairs}
            for name,val in pieces.items():split[name]+=val
            direct=c*dot(T[j],GA[k]@GA[m-k]-GB[k]@GB[m-k])
            assert abs(sum(pieces.values())-direct)<1.e-8*max(1.,abs(direct)),(n,j,k,pieces,direct)
            rows.append(dict(k=k,coefficient=c,direct=direct,pieces=pieces))
        nonlin.append(dict(j=j,terms=rows,total=sum(r["direct"] for r in rows)))
      totals={"pressure":sum(pressure),"self":sum(r["total"] for r in nonlin),"visc_direct":sum(viscosity)}
      errors={k:abs(v-d["derivatives"][k][n])/max(1.,abs(d["derivatives"][k][n])) for k,v in totals.items()}
      assert max(errors.values())<1.e-8,(n,errors)
      errGamma=abs(sum(totals.values())-d["derivatives"]["Gamma_prime"][n])/max(1.,abs(d["derivatives"]["Gamma_prime"][n]))
      assert errGamma<1.e-8,errGamma
      out.append(dict(order=n,pressure_by_Tj=pressure,viscosity_by_Tj=viscosity,nonlinear_by_Tj=nonlin,nonlinear_strain_rotation_totals=split,totals=totals,source_scaled_errors=errors,Gamma_scaled_error=errGamma))
    return dict(id=d["id"],state=d["state"],t=d["t"],field_sha=d["field_sha"],pair_sha=d["pair_sha"],terms=out)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--input",required=True);p.add_argument("--output",default="signed_leibniz_audit.json");a=p.parse_args()
    files=list(Path(a.input).rglob("signed_material_jets.json"));assert len(files)==4,files
    result=[audit(json.loads(f.read_text())) for f in files]
    Path(a.output).write_text(json.dumps(result,indent=2))
    for r in result:print("LEIBNIZ_RESULT",json.dumps(r),flush=True)

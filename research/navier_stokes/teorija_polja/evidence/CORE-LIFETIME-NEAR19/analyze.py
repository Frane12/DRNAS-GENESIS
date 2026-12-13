"""Postprocess sampled diagnostics; linear interpolation is not interval enclosure."""
import json,sys
from pathlib import Path

def segment(a,b,threshold=0.,inclusive=False):
    # parameter interval on which linear interpolant exceeds threshold
    a-=threshold; b-=threshold
    if a==0 and b==0:return (0.,1.) if inclusive else None
    if a>=0 and b>=0:return 0.,1.
    if a<=0 and b<=0:return None
    x=-a/(b-a)
    return (0.,x) if a>0 else (x,1.)

def integral(a,b,l,h,dt):
    return dt*((h-l)*a+(b-a)*(h*h-l*l)/2)

def analyze(data):
    rho=1/16; nu=data["nu"]; E0=data["rows"][0]["E"]; out=[]
    for K in (4,8,16):
        rows=[x for x in data["rows"] if x["K"]==K]
        if len(rows)<2:continue
        pos=neg=duration=active=activeB=weighted=0.; crossings=[]
        current=longest=0.; first_turn=None
        for a,b in zip(rows,rows[1:]):
            dt=b["t"]-a["t"]; v=a["qdot"]; z=b["qdot"]
            weighted+=nu*K*K*integral(a["B"],b["B"],0,1,dt)
            p=segment(v,z); n=segment(-v,-z)
            if p:
                l,h=p; pos+=integral(v,z,l,h,dt); duration+=dt*(h-l)
                if l>0:current=0.
                current+=dt*(h-l);longest=max(longest,current)
                if h<1:current=0.
            else: current=0.
            if n:neg+=integral(-v,-z,*n,dt)
            if v>0 and z<0 and first_turn is None:first_turn=a["t"]+dt*v/(v-z)
            q=segment(a["q"],b["q"],rho,inclusive=True)
            if p and q:
                l=max(p[0],q[0]);h=min(p[1],q[1])
                if h>l:
                    active+=dt*(h-l);activeB+=nu*K*K*integral(a["B"],b["B"],l,h,dt)
            if a["q"]<rho<=b["q"] and b["q"]>a["q"]:
                crossings.append(a["t"]+dt*(rho-a["q"])/(b["q"]-a["q"]))
        out.append(dict(K=K,tau=1/(nu*K*K),t_start=rows[0]["t"],t_end=rows[-1]["t"],
             qmax=max(x["q"] for x in rows),qfinal=rows[-1]["q"],first_turn=first_turn,
             upcrossings=crossings,positive_duration=duration,longest_positive=longest,
             positive_variation=pos,negative_variation=neg,
             variation_defect=abs(pos-neg-(rows[-1]["q"]-rows[0]["q"])),
             active_duration=active,active_dimensionless=nu*K*K*active,
             active_weighted_B=activeB,all_weighted_B=weighted,
             max_identity=max(abs(x["identity"]) for x in rows)))
    dissipated=E0-data["rows"][-1]["E"]
    return dict(n=data["n"],dt=data["dt"],T=data["T"],E0=E0,Efinal=data["rows"][-1]["E"],
      dissipated=dissipated,weighted_sum=sum(x["all_weighted_B"] for x in out),
      budget=(8/3)*dissipated,panels=out,
      scope="sampled periodic Galerkin; piecewise linear interpolation; no continuous enclosure")
if __name__=="__main__":
    result=analyze(json.loads(Path(sys.argv[1]).read_text()))
    Path(sys.argv[2]).write_text(json.dumps(result,indent=2))
    print("LIFETIME19_SUMMARY",json.dumps(result),flush=True)

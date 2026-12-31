#!/usr/bin/env python3
"""Replay signed relative high-gradient handoff from already committed native tensors.
No new fluid evolution or numerical convergence certification."""
import json, pathlib
root=pathlib.Path(__file__).parent
def read(n): return json.loads((root/n).read_text())
def trap(rows,k): return sum((b["t"]-a["t"])*(a[k]+b[k])/2 for a,b in zip(rows,rows[1:]))
def events(rows,k):
    return [{"direction":"-+" if b[k]>0 else "+-","lo":a["t"],"hi":b["t"],"left":a[k],"right":b[k]} for a,b in zip(rows,rows[1:]) if a[k]*b[k]<0]
def row(r):
    h=r["Z_H"]; b=r["Z_zone"][1]/h; a=1-b
    c=r["channel"]; v=r["visc_zone"]; L=r["label_flux"]; y=r["material_rate"]
    p=r["pressure_channel"]
    q=dict(t=r["t"],b=b,Y_A=y[0],Y_B=y[1],Y_H=r["Y_H"],cAB=c[1][0],cBA=c[0][1],
        rawGap=c[1][0]-c[0][1],cross=(a*c[1][0]-b*c[0][1])/h,
        self=(a*c[1][1]-b*c[0][0])/h,visc=(a*v[1]-b*v[0])/h,
        label=-L/h,rate=(a*y[1]-b*y[0])/h,kinPressureB=r["kinetic_pressure"][1],
        pCross=(a*p[1][0]-b*p[0][1])/h)
    q["defect"]=q["rate"]-q["cross"]-q["self"]-q["visc"]-q["label"]
    return q
def summarize(j):
    a=[row(r) for r in j["rows"]]
    keys=["rawGap","cross","self","visc","label","rate","Y_A","Y_B","Y_H","pCross","kinPressureB"]
    ints={k:trap(a,k) for k in keys}
    delta=a[-1]["b"]-a[0]["b"]
    share50=next(([r["t"],s["t"]] for r,s in zip(a,a[1:]) if r["b"]<.5<=s["b"]),None)
    return dict(N=j["N"],method=j["method"],n=len(a),initial=a[0],mid=a[len(a)//2],end=a[-1],
        deltaB=delta,integrals=ints,events={k:events(a,k) for k in keys},
        positiveCount={k:sum(r[k]>0 for r in a) for k in keys},maxDefect=max(abs(r["defect"]) for r in a),
        minShare=min(r["b"] for r in a),maxShare=max(r["b"] for r in a),closure=delta-ints["rate"],share50=share50)
def pairs(r):
    h=r["SZ"][0][2][2]+r["SZ"][1][2][2]; b=r["SZ"][1][2][2]/h
    c=r["CZ"]
    mat=[[( (1-b)*c[1][0][2][2][p][q]-b*c[0][1][2][2][p][q])/h for q in range(3)] for p in range(3)]
    return dict(t=r["t"],b=b,h=h,mat=mat,total=sum(sum(x) for x in mat),MM=mat[1][1])
if __name__=="__main__":
    names=read("channels_summary.json")["runs"]
    report={n:summarize(read(n)) for n in names}
    rows=[pairs(r) for i in range(1,6) for r in read(f"multilevel_128_dense_part_{i}.json")["rows"]]
    ints=[[sum((b["t"]-a["t"])*(a["mat"][p][q]+b["mat"][p][q])/2 for a,b in zip(rows,rows[1:])) for q in range(3)] for p in range(3)]
    total=sum(sum(x) for x in ints)
    report["dense128"]=dict(rows=rows,integrals=ints,total=total,MM_share=ints[1][1]/total)
    report["primary_pairs"]={str(N):[pairs(r) for r in read(f"multilevel_{N}_minmod.json")["rows"]] for N in (96,160)}
    print(json.dumps(report,indent=2))

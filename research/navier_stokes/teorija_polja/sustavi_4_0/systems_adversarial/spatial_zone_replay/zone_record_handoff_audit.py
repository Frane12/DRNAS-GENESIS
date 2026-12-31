#!/usr/bin/env python3
"""Exact discrete product rule on existing saved high-gradient arrays.
Sampled high record only, no continuum certification."""
import math,json,pathlib
root=pathlib.Path(__file__).parent
def read(n): return json.loads((root/n).read_text())
def run(j):
    rows=j["rows"]; R0=R=rows[0]["Z_H"]
    q=[z/R for z in rows[0]["Z_zone"]]
    W=[0.0]*len(q); P=W.copy(); I=W.copy(); maxdef=0.; nrec=0
    for p,r in zip(rows,rows[1:]):
        old=R; R=max(R,r["Z_H"]); rho=math.log(R/R0); w=1/(1+rho)
        q1=[z/R for z in r["Z_zone"]]; nrec+=R>old
        for i in range(len(q)):
            dw=w*(r["Z_zone"][i]-p["Z_zone"][i])/R
            dp=w*q[i]*(1-old/R); di=w*(q1[i]-q[i])
            maxdef=max(maxdef,abs(dw-dp-di)); W[i]+=dw; P[i]+=dp; I[i]+=di
        q=q1
    rho=math.log(R/R0)
    return dict(R0=R0,R=R,rho=rho,log=math.log1p(rho),W=W,P=P,I=I,nrec=nrec,maxdef=maxdef,deltaW=sum(W),q=q)
if __name__=="__main__":
    print(json.dumps({n:run(read(n)) for n in read("channels_summary.json")["runs"]},indent=2))

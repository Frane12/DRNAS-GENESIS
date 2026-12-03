#!/usr/bin/env python3
"""Independent offline arithmetic/certificate replay of the archived MARGINAL41 worker.

This does not call the solver, launch a worker, register a theorem, or trust
archived eligibility flags. It is a second implementation for the specific
seven-case, 16-row-per-case catalog and the original one-hot DIMACS encoding.
The downloaded ZIP digest must be supplied from a trusted source. This checks
archive byte binding and the recorded revision, not Git checkout provenance
or an independent continuum proof of the Fourier inequalities.
"""
import argparse
import hashlib
import itertools
import json
import math
import sys
import zipfile
from fractions import Fraction as Q
from pathlib import Path

PIN="440e2370b11b06aafcc439a8dc12452b5b423c23"
SCOPE="R3_SINGLE_PACKET_MARGINAL_HEAT_CLOCK_FULL_RESIDUAL"
GRID=((Q(1,4),Q(1,4)),(Q(1,4),Q(1,2)),(Q(1,8),Q(3,4)),
      (Q(1,16),Q(7,8)),(Q(1,32),Q(15,16)),(Q(1,64),Q(31,32)),
      (Q(1,128),Q(63,64)),(Q(1,256),Q(127,128)))
CASES=((Q(1),Q(1)),(Q(1),Q(4)),(Q(1),Q(8)),(Q(1),Q(16)),
       (Q(2),Q(8)),(Q(3,2),Q(5)),(Q(2),Q(3)))
L=Q(693147,10**6)
R=2**24
C=sum((Q(32,(32+i)**2+(32+j)**2) for i in range(8) for j in range(8)),Q(0))
C2=sum((Q(8,(32+i+a)**2+(32+j+b)**2) for i in range(8) for j in range(8)
        for a,b in itertools.product((0,1),repeat=2)),Q(0))

def need(ok,msg):
    if not ok:
        raise ValueError(msg)

def sha(b):
    return hashlib.sha256(b).hexdigest()

def cap(K,B):
    k=K//L;r=Q(math.ceil(R*(K-k*L)),R)
    need(0<=r<1,"cap range")
    v=sum((r**i/math.factorial(i) for i in range(7)),Q(0))+r**7/Q(630)/(8-r)
    zz=math.ceil(R*v)
    return k,r,zz,min(Q(B),Q(zz*2**k,R))

def calc(nu,M,i,j):
    b,a=(x*nu for x in GRID[i]);q=2**j
    J=M*M*Q((q*q+1)**2,2*q**4)/nu;K=J/a;K1=K*C
    F0=M*M*Q((q*q+1)*(7*q*q+4),2*q**5)/nu
    F1=M*M*Q((q*q+1)*((24*j+7)*q*q+4),2*q**6)/nu
    F2=M*M*Q((q*q+1)*(56*j-59),10*q**4)/nu
    FF=min(F0,F1);Fn=min(FF,F2)
    B=2**math.ceil(100*K/69);h=5*K/8
    w=min((2*h*h+4*h+6)/(3*(h*h+2*h+2)),Q(B-1,B)/K)
    target=b/(4*B);_,_,_,B0=cap(K,B);k,r,zz,B1=cap(K1,B)
    s0=max(b/B-FF*w,b/B-Fn*w,(b*K-Fn*(B0-1))/(B0*K))
    s1=max(s0,(b*K1-Fn*(B1-1))/(B1*K1))
    return dict(b=b,a=a,K=K,Fnew=Fn,B=Q(B),B0=B0,K1=K1,B1=B1,target=target,
                old_sup=s0,new_sup=s1,k=k,r=r,z=zz,F=FF,w=w,J=J)

def bound(row,d):
    b,a,eps,K,K1,Fn,B,B0,B1=[Q(row[x]) for x in
        ("b","a","new_radius","K","K1","Fnew","B","B0","B1")]
    nu=Q(row["nu"]);mass=Q(row["M"])*(1+Q(1,2**(2*row["j"])))
    q=min(B*(eps+d["F"]*d["w"]),B*(eps+Fn*d["w"]),
          B0*eps+(B0-1)*Fn/K,B1*eps+(B1-1)*Fn/K1)
    need(0<=eps<=q<b and nu-b-a>0,"strict original admission")
    base=nu-b-a;c=(eps+q*K1+Fn)/base;c2=(eps+q*K*C2+Fn)/base
    candidates=sorted({a}|{(nu-q)*Q(i,16) for i in range(1,16)})
    opts=[((eps+q*K*C2*a/t+Fn)/(nu-q-t),t) for t in candidates if t<nu-q]
    c3,_=min(opts);need(c3<=c2<=c,"monotone occupation cap")
    def windows(d,t,cb):
        out=[]
        for z,s in ((2*cb,6*mass),(2*q/d,6*mass+4*nu*(q*K*a/t+Fn)/d)):
            if z<1:
                h=(1-z)/(2*s);need(h>0 and z+s*h<1,"strict window")
                out.append(h)
        return max(out,default=Q(0))
    h0=windows(base,a,c);h2=windows(base,a,c2)
    h3=max([windows(nu-q-t,t,(eps+q*K*C2*a/t+Fn)/(nu-q-t))
            for t in candidates if t<nu-q]+[h2])
    need(h3>=h0,"lost window")
    return c,c2,c3,h0,h3

def audit(path,expected):
    need(sha(path.read_bytes())==expected,"ZIP digest")
    need(2*sum((Q(1,(2*n+1)*3**(2*n+1)) for n in range(7)),Q(0))>L,
         "log lower witness")
    with zipfile.ZipFile(path) as z:
        need(len(z.namelist())==len(set(z.namelist())),"duplicate ZIP member")
        read=z.read
        def js(n):return json.loads(read(n))
        def hs(n):return sha(read(n))
        ledger=js("ledger.json");plan=js("plan.json")
        manifest={x["path"]:x["sha256"] for x in ledger["artifacts"]}
        need(len(manifest)==len(ledger["artifacts"]) and
             all(hs(k)==v for k,v in manifest.items()),"ledger hashes")
        need(set(manifest)=={n for n in z.namelist() if n.startswith("worker-evidence/")
                             and not n.endswith("/")},"manifest coverage")
        need(ledger["worker_sha"]==plan["worker"]["sha"]==PIN and
             ledger["worker"]==plan["worker"]["id"]=="R3-MARGINAL-CLOCK41" and
             ledger["worker_status"]=="EXECUTED_RESEARCH" and
             plan["selection"]=="AUDITED_NATIVE_SAT" and
             plan["cnf_sha256"]==hs("selection.cnf") and
             plan["certificate_sha256"]==hs("selection.cert"),"source and selection")
        counts={"SAT":0,"UNSAT":0}
        def verify(name,status,eligible=None):
            lines=read(name+".cnf").decode().splitlines();header=lines[0].split()
            need(header[:2]==["p","cnf"],"DIMACS")
            n,m=map(int,header[2:]);cs=[]
            for l in lines[1:]:
                v=list(map(int,l.split()))
                need(v and v[-1]==0 and all(0<abs(x)<=n for x in v[:-1]),"clause")
                cs.append(v[:-1])
            need(len(cs)==m,"clause count")
            if eligible is not None:
                exact=[list(range(1,n+1))]+[[-i,-j] for i,j in
                    itertools.combinations(range(1,n+1),2)]+[[-i] for i in
                    range(1,n+1) if i not in eligible]
                need(cs==exact,"finite encoding drift")
            cert=read(name+".cert").decode().split();counts[status]+=1
            if status=="SAT":
                need(cert[0]=="v" and cert[-1]=="0","model format")
                vals=list(map(int,cert[1:-1]));model=set(vals)
                need(sorted(map(abs,vals))==list(range(1,n+1)) and
                     all(any(v in model for v in c) for c in cs),"model")
                return {v for v in vals if v>0}
            need(cert==["0"],"only empty-clause RUP supported")
            assigned=set()
            while True:
                left=[[x for x in c if -x not in assigned] for c in cs
                      if not any(x in assigned for x in c)]
                if any(not c for c in left):break
                units={c[0] for c in left if len(c)==1}
                need(units-assigned,"RUP failed")
                assigned|=units
                if any(-x in assigned for x in assigned):break
        need(verify("selection","SAT",{63})=={63},"selected route")
        verify("negative_control","UNSAT")
        results=[];rows_count=0;prefix_count=0
        for case,(nu,M) in enumerate(CASES):
            p=f"worker-evidence/ns_r3_marginal_clock41_results/case-{case}/"
            arc=js(p+"candidates.json");summary=js(p+"summary.json")
            rows=arc["rows"]
            need(arc["source_revision"]==PIN and arc["scope"]==SCOPE and
                 len(rows)==16 and Q(summary["nu"])==nu and Q(summary["M"])==M,
                 "case identity")
            ds=[]
            for idx,row in enumerate(rows):
                i=idx//2;j=row["j"];label="old" if idx%2==0 else "new"
                mode="PAIRED" if idx%2==0 else "WIDTH"
                need(row["scope"]==SCOPE and row["index"]==i and row["mode"]==mode and
                     Q(row["nu"])==nu and Q(row["M"])==M and type(j) is int and
                     4<=j<=2048 and row["bins"]==8 and Q(row["factor"])==C,"row identity")
                d=calc(nu,M,i,j);ds.append(d)
                for key in ("b","a","K","Fnew","B","B0","K1","B1","target",
                            "old_sup","new_sup","k","r","z"):
                    need(Q(row[key])==d[key],"rational replay "+key)
                for tag in ("old","new"):
                    ok=d[tag+"_sup"]>d["target"]
                    need(row[tag+"_ok"] is ok and Q(row[tag+"_radius"])==
                         ((d[tag+"_sup"]+d["target"])/2 if ok else 0),"radius")
                need(row[label+"_ok"] and row["new_ok"],"admission");rows_count+=1
                for k in range(4,j):
                    dx=calc(nu,M,i,k)
                    need(dx[label+"_sup"]<=dx["target"],"nonminimal width");prefix_count+=1
            pool=set(range(1,17,2))
            gain={i for i in pool if Q(rows[i-1]["new_radius"])>Q(rows[i-1]["old_radius"])}
            wide={i for i in range(2,17,2) if rows[i-1]["j"]<rows[i-2]["j"]}
            need(summary["paired_gain"]==len(gain) and summary["wider_witnesses"]==len(wide),
                 "catalog comparison")
            eligible={"gain":gain,"wider":wide,"empty":set()}
            for label in ("old","new"):
                best=max(pool,key=lambda i:(Q(rows[i-1][label+"_radius"]),-i))
                need(Q(summary[label+"_radius"])==Q(rows[best-1][label+"_radius"]),"best radius")
                eligible[label]={best}
                eligible[label+"_strictly_better"]={i for i in pool if
                    Q(rows[i-1][label+"_radius"])>Q(rows[best-1][label+"_radius"])}
            for label,e in eligible.items():
                rec=summary["decisions"][label];status="SAT" if e else "UNSAT"
                need(rec["status"]==status and js(p+label+".audit.json")["status"]==status,
                     "decision status")
                for key,f in (("rows_sha256","candidates.json"),("cnf_sha256",label+".cnf"),
                              ("certificate_sha256",label+".cert"),("audit_sha256",label+".audit.json")):
                    need(rec[key]==hs(p+f),"receipt hash")
                model=verify(p+label,status,e)
                if e:need(model=={rec["selected"]} and rec["selected"] in e,"receipt model")
            best=next(iter(eligible["new"]))
            cs=bound(rows[best-1],ds[best-1])
            allcs=[bound(row,d) for row,d in zip(rows,ds)]
            results.append(dict(case=case,nu=str(nu),M=str(M),c=float(cs[0]),
                c_refined=float(cs[2]),reduction=float(1-cs[2]/cs[0]),h_old=float(cs[3]),
                h_new=float(cs[4]),rows_windows_old=sum(x[3]>0 for x in allcs),
                rows_windows_new=sum(x[4]>0 for x in allcs)))
        return dict(zip_sha256=expected,ledger_sha256=hs("ledger.json"),hashes=len(manifest),
            rows=rows_count,prefixes=prefix_count,certificates=counts,results=results,
            source_revision=PIN,source_checkout_replay="NOT_RUN",
            new_native_decision="NOT_RUN",analytic_review="PENDING",
            registered_nhc_certificate=False,universal_regularity="UNKNOWN")

if __name__=="__main__":
    if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(100000)
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive",required=True,type=Path)
    p.add_argument("--sha256",required=True)
    a=p.parse_args()
    print(json.dumps(audit(a.archive,a.sha256),sort_keys=True,indent=2))

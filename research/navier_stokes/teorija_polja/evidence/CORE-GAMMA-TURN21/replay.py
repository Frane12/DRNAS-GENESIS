"""Replay diagnostics, not DNS fields or interval bounds. Historical derivatives only."""
import json,sys,bisect
from pathlib import Path

def sgn(x,tol=1e-14):
    return int(x>tol)-int(x< -tol)

def enrich(r):
    r=dict(r); c=r["cap"]; r["M"]=r["near"]+r["remote"]-r["diss"]
    r["gamma"]=r["near"]/c if c>1e-12 else None
    r["threshold"]=(r["diss"]-r["remote"])/c if c>1e-12 else None
    r["reserve"]=r["gamma"]-r["threshold"] if r["gamma"] is not None else None
    return r

def analyze(data):
    panels=[]
    for K in (4,8,16):
        rows=[enrich(x) for x in data["rows"] if x["K"]==K]
        if len(rows)<2:continue
        times=[r["t"] for r in rows]; dt=data["dt"]
        def index(t):
            i=bisect.bisect_left(times,t)
            opts=[j for j in (i-1,i) if 0<=j<len(times)]
            j=min(opts,key=lambda j:abs(times[j]-t))
            return j if abs(times[j]-t)<=dt*1e-4+1e-9 else None
        valid=[x for x in rows if x["reserve"] is not None]
        above=[x for x in valid if x["threshold"]>1+1e-10]
        err=max((abs(x["M"]-x["cap"]*x["reserve"]) for x in valid),default=0.)
        transitions=[]
        for a,b in zip(rows,rows[1:]):
            if a["M"]*b["M"]>=0:continue
            kind="down" if a["M"]>0 else "up"
            rec={"type":kind,"bracket":[a["t"],b["t"]],
                 "root_interp":a["t"]+(b["t"]-a["t"])*a["M"]/(a["M"]-b["M"])}
            if a["reserve"] is not None and b["reserve"] is not None:
                rec.update(gamma_delta=b["gamma"]-a["gamma"],threshold_delta=b["threshold"]-a["threshold"],
                           reserve_delta=b["reserve"]-a["reserve"])
            transitions.append(rec)
        scores={str(h):dict(n=0,first=0,second=0,selected=0,selected_correct=0) for h in (.05,.2,.4)}
        adaptive=[]
        # Fixed historical differencing window; no future inputs to the predictor.
        for i,b in enumerate(rows):
            j=index(b["t"]-.05); k=index(b["t"]-.1)
            if j is None or k is None or not k<j<i:continue
            a,z=rows[j],rows[k]
            q2=(b["M"]-a["M"])/(b["t"]-a["t"])
            prev=(a["M"]-z["M"])/(a["t"]-z["t"])
            q3proxy=abs(q2-prev)/((b["t"]-z["t"])/2)
            candidates=[]
            for h in (.05,.2,.4):
                f=index(b["t"]+h)
                if f is None:continue
                truth=sgn(rows[f]["q"]-b["q"]); first=h*b["M"]; second=first+.5*h*h*q2
                rec=scores[str(h)];rec["n"]+=1
                rec["first"]+=sgn(first)==truth;rec["second"]+=sgn(second)==truth
                # Heuristic only: past curvature is not a bound on future q'''.
                if abs(second)>2*q3proxy*h**3/6 and sgn(second)!=0:
                    rec["selected"]+=1;rec["selected_correct"]+=sgn(second)==truth
                    candidates.append((h,sgn(second)==truth))
            if candidates:adaptive.append(max(candidates,key=lambda x:x[0]))
        panels.append(dict(K=K,samples=len(rows),defined=len(valid),threshold_above_one=len(above),
             above_one_positive_rate=sum(x["M"]>1e-12 for x in above),max_identity_defect=err,
             transitions=transitions,scores=scores,adaptive_n=len(adaptive),adaptive_correct=sum(ok for _,ok in adaptive),
             adaptive_horizon_counts={str(h):sum(v==h for v,_ in adaptive) for h in (.05,.2,.4)}))
    return dict(n=data["n"],dt=data["dt"],panels=panels,scope="retrospective archive diagnostics, overlapping windows, no interval remainder bound or independent holdout")
if __name__=="__main__":
    result=analyze(json.loads(Path(sys.argv[1]).read_text()))
    Path(sys.argv[2]).write_text(json.dumps(result,indent=2,allow_nan=False))
    for p in result["panels"]:print("GAMMA21_PANEL",json.dumps(dict(n=result["n"],dt=result["dt"],**p)),flush=True)

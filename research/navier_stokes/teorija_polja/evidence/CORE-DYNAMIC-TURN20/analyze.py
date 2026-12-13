"""Archive-only dynamic-coefficient analysis; forecasts are retrospective."""
import json,sys,math
from pathlib import Path
from statistics import mean

def enrich(x):
    y=dict(x)
    for j,key,cap in (("b","near","cap"),("a","remote","capr")):
        y["gamma_"+j]=x[key]/x[cap] if x[cap]>0 else 0.
    y["M"]=x["near"]+x["remote"]-x["diss"]
    y["Lambda"]=(x["near"]+x["remote"])/x["diss"] if x["diss"]>0 else None
    return y

def changes(a,b):
    # Exact finite difference product rule, including changes in gamma.
    g=c=0.
    for j,cap in (("b","cap"),("a","capr")):
        ga,gb=a["gamma_"+j],b["gamma_"+j]
        ca,cb=a[cap],b[cap]
        g+=(ca+cb)/2*(gb-ga)
        c+=(ga+gb)/2*(cb-ca)
    d=b["diss"]-a["diss"]
    return g,c,d

def first_turn(rows,start=0):
    for a,b in zip(rows[start:],rows[start+1:]):
        if a["M"]>0 and b["M"]<=0:
            t=a["t"]+(b["t"]-a["t"])*a["M"]/(a["M"]-b["M"])
            return t,a["t"],b["t"]
    return None

def analyze(data):
    panels=[]
    for K in (4,8,16):
        rows=[enrich(x) for x in data["rows"] if x["K"]==K]
        if len(rows)<2:continue
        errs=[]; gammas=[]
        for a,b in zip(rows,rows[1:]):
            g,c,d=changes(a,b)
            errs.append(abs((b["M"]-a["M"])-(g+c-d)))
            gammas.append(max(abs(a["gamma_a"]),abs(a["gamma_b"])))
        turn=first_turn(rows)
        # Uniform time grid of forecast origins, independent of sign outcomes.
        # All origins selected in advance for this replay; this is NOT a fresh blind test.
        origins=[i/4 for i in range(1,12)]
        forecasts=[]
        for origin in origins:
            i=min(range(len(rows)),key=lambda i:abs(rows[i]["t"]-origin))
            b=rows[i]
            if abs(b["t"]-origin)>data["dt"]/2+1e-8 or b["M"]<=0:continue
            k=min(range(i+1),key=lambda k:abs(rows[k]["t"]-(origin-.1)))
            a=rows[k]; dt=b["t"]-a["t"]
            if dt<=0:continue
            g,c,d=changes(a,b)
            dynamic=(g+c-d)/dt
            frozen=(b["gamma_b"]*(b["cap"]-a["cap"])+b["gamma_a"]*(b["capr"]-a["capr"])-d)/dt
            truth=first_turn(rows,i)
            record=dict(origin=b["t"],M=b["M"],Lambda=b["Lambda"],dynamic_slope=dynamic,
                        gamma_slope=g/dt,capacity_slope=c/dt,dissipation_slope=d/dt,
                        frozen_slope=frozen,observed_turn=truth[0] if truth else None)
            for name,slope in (("dynamic",dynamic),("frozen",frozen)):
                prediction=b["t"]-b["M"]/slope if slope<0 else None
                record[name+"_prediction"]=prediction
                record[name+"_error"]=abs(prediction-truth[0]) if prediction is not None and truth else None
            forecasts.append(record)
        turn_data=None
        if turn:
            t,l,h=turn
            a=next(x for x in rows if x["t"]==l);b=next(x for x in rows if x["t"]==h)
            # Last 0.1 before sampled upper end; retrospective attribution, not an enclosure.
            s=min(rows,key=lambda x:abs(x["t"]-(h-.1)))
            g,c,d=changes(s,b)
            turn_data=dict(t=t,bracket=[l,h],start=s["t"],end=h,delta_gamma=g,delta_capacity=c,delta_dissipation=d,
                           delta_M=b["M"]-s["M"],gamma_b_before=a["gamma_b"],gamma_b_after=b["gamma_b"],
                           Lambda_before=a["Lambda"],Lambda_after=b["Lambda"])
        paired=[x for x in forecasts if x["dynamic_error"] is not None and x["frozen_error"] is not None]
        panels.append(dict(K=K,samples=len(rows),max_product_defect=max(errs),max_gamma=max(gammas),
                           turn=turn_data,forecasts=forecasts,paired_count=len(paired),
                           paired_dynamic_mae=mean(x["dynamic_error"] for x in paired) if paired else None,
                           paired_frozen_mae=mean(x["frozen_error"] for x in paired) if paired else None,
                           dynamic_predictions=sum(x["dynamic_prediction"] is not None for x in forecasts),
                           frozen_predictions=sum(x["frozen_prediction"] is not None for x in forecasts)))
    return dict(n=data["n"],dt=data["dt"],T=data["T"],panels=panels,
                scope="retrospective causal-prefix extrapolation on known trajectory; no independent holdout or interval enclosure")
if __name__=="__main__":
    result=analyze(json.loads(Path(sys.argv[1]).read_text()))
    Path(sys.argv[2]).write_text(json.dumps(result,indent=2,allow_nan=False))
    for panel in result["panels"]:
        print("TURN20_PANEL",json.dumps(dict(n=result["n"],dt=result["dt"],**{k:v for k,v in panel.items() if k!="forecasts"})),flush=True)
    for panel in result["panels"]:
        for f in panel["forecasts"]:print("TURN20_FORECAST",json.dumps(dict(n=result["n"],dt=result["dt"],K=panel["K"],**f)),flush=True)

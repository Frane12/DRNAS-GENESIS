"""ASTRO-07: hypothetical planetary-defense experiment; not a mission design."""
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile
import time
from .solar import BODIES,horizons,norm,sub,cross,events
from .atlas import unit
from .keyhole import EPOCH,START,END,seconds_at
SOURCE=Path(__file__).with_name("defense.cpp")
DATES=["2029-04-01","2029-04-08","2029-05-01","2030-04-01","2034-04-01","2035-10-01"]
TARGET=100000.
MAGNITUDES=(0.0001,0.001,0.01,0.1,1.) # m/s; sampled grid, not optimized continuous minimum
def acceptable(row):
    return row["status"]=="NO_CROSSING_DETECTED" and row["return2036_km"] is not None and row["return2036_km"]>=TARGET and row["kick_applied"]
def run(task,out,seconds=600):
    if type(task) is not dict or task:raise ValueError("ASTRO-07 accepts an empty task only")
    if not math.isfinite(seconds) or not 0<seconds<=600:raise ValueError("Invalid deadline")
    start=time.monotonic()
    def remaining():
        t=seconds-(time.monotonic()-start)
        if t<=0:raise TimeoutError("ASTRO-07 deadline")
        return t
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    states=[];provenance=[]
    for name,code,_ in BODIES:
        s,p=horizons(code,EPOCH,min(30,remaining()))
        if len(s)!=6 or not all(map(math.isfinite,s)):raise ValueError("Invalid JPL state")
        states.append(s);provenance.append({"body":name,**p})
    along=unit(sub(states[11][3:],states[0][3:]))
    normal=unit(cross(sub(states[11][:3],states[0][:3]),along))
    # ASTRO-06 counterfactual; not the observed Apophis trajectory.
    hypothetical=[s.copy() for s in states]
    for k in range(3):hypothetical[11][k]+=1000*along[k]-1007.8125*normal[k]
    (out/"initial.json").write_text(json.dumps({"epoch_tdb":EPOCH,"nominal":states,"counterfactual":hypothetical,"provenance":provenance},indent=2))
    rows=[]
    with tempfile.TemporaryDirectory() as tmp:
        tmp=Path(tmp);exe=tmp/"defense";inp=tmp/"state";enc=tmp/"events.csv"
        subprocess.run(["g++","-std=c++17","-O2","-Wall","-Wextra",str(SOURCE),"-o",str(exe)],check=True,timeout=remaining(),capture_output=True)
        def evaluate(date,dv,axis,fine=False,nominal=False):
            st=states if nominal else hypothetical
            inp.write_text(f"{len(BODIES)} 3 11\n"+"\n".join(" ".join(map(str,[b[2],*s])) for b,s in zip(BODIES,st))+"\n")
            day=seconds_at(date)//86400
            proc=subprocess.run([str(exe),str(inp),str(END//86400),str(.002 if fine else .02),str(2 if fine else 4),"/dev/null",str(enc),str(day),str(dv),str(axis)],timeout=remaining(),capture_output=True,text=True)
            if proc.returncode not in (0,10):raise RuntimeError(proc.stderr[:500])
            ev=events(enc)
            if any(not math.isfinite(v) for e in ev for v in e.values()):raise ValueError("Nonfinite event")
            kick=[line.split() for line in proc.stdout.splitlines() if line.startswith("KICK ")]
            applied=len(kick)==1 and abs(float(kick[0][1])-day*86400)<1e-5 and abs(float(kick[0][2])-dv/1000)<1e-12
            if not applied and proc.returncode==0:raise ValueError("Missing exact-time impulse")
            imp=ev[-1] if proc.returncode==10 and ev else None
            event=min((e for e in ev if START<=e["seconds"]<=END),key=lambda e:e["distance_km"],default=None)
            row={"date":date,"dv_m_s":dv,"axis":("tangent","normal")[axis],"fine":fine,"nominal":nominal,"kick_applied":applied,"return2036_km":event["distance_km"] if event else None,"return_seconds":event["seconds"] if event else None,"min_detected_distance_km":min((e["distance_km"] for e in ev),default=None),"status":"CROSSING_2036" if imp and START<=imp["seconds"]<=END else "OTHER_CROSSING" if imp else "NO_CROSSING_DETECTED"}
            rows.append(row);return row
        baseline=evaluate(DATES[0],0,0,True)
        nominal=evaluate(DATES[0],0,0,True,True)
        if baseline["status"]!="CROSSING_2036" or nominal["status"]!="NO_CROSSING_DETECTED":raise ValueError("Positive/negative control changed; no defensible comparison")
        best=[]
        for date in DATES:
            candidates=[]
            for mag in MAGNITUDES:
                for axis in (0,1):
                    for sign in (-1,1):
                        r=evaluate(date,mag*sign,axis)
                        if acceptable(r):candidates.append((r,axis))
                if candidates:break
            confirmed=[]
            for r,axis in candidates:
                f=evaluate(date,r["dv_m_s"],axis,True)
                if acceptable(f):confirmed.append({"coarse":r,"fine":f,"distance_difference_km":abs(r["return2036_km"]-f["return2036_km"])})
            best.append({"date":date,"smallest_confirmed_sample_m_s":min((abs(x["fine"]["dv_m_s"]) for x in confirmed),default=None),"confirmed":confirmed})
    with (out/"defense.csv").open("w") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    svg=['<svg xmlns="http://www.w3.org/2000/svg" width="900" height="500"><rect width="900" height="500" fill="white"/><g font-family="sans-serif" fill="#20354b"><text x="100" y="32" font-size="23">ASTRO-07 | Timing and sampled deflection effort</text><text x="100" y="55" font-size="13">Counterfactual orbit only; target 100,000 km geocentric distance in 2036</text>']
    for i in range(5):
        y=410-75*i
        svg.append(f'<path d="M100 {y} H850" stroke="#e0e5ed"/><text x="92" y="{y+4}" text-anchor="end" font-size="12">{10**(i-4):g}</text>')
    for i,b in enumerate(best):
        x=130+i*135;v=b["smallest_confirmed_sample_m_s"]
        svg.append(f'<text x="{x}" y="438" text-anchor="middle" font-size="12">{b["date"]}</text>')
        if v is not None:
            y=410-75*(math.log10(v)+4)
            svg.append(f'<circle cx="{x}" cy="{y}" r="6" fill="#217bb5"/><text x="{x}" y="{y-12}" text-anchor="middle" font-size="12">{v:g}</text>')
        else:svg.append(f'<text x="{x}" y="85" text-anchor="middle" font-size="12">not confirmed</text>')
    svg.append('<text x="475" y="472" font-size="14" text-anchor="middle">Intervention date (TDB)</text><text x="20" y="250" transform="rotate(-90 20 250)" text-anchor="middle" font-size="13">Smallest confirmed sampled |delta-v| (m/s)</text></g></svg>')
    (out/"defense.svg").write_text("".join(svg))
    result={"module":"ASTRO-07","job_state":"COMPLETED","verdict":"RESEARCH_ONLY","physical_validation":False,"claims":[],"memory":{"write":"NOT_STORED"},"source":"JPL_HORIZONS","epoch_tdb":EPOCH,"target2036_geocentric_km":TARGET,"nominal_control":nominal,"counterfactual_control":baseline,"by_date":best,"evaluations":len(rows),"elapsed_s":time.monotonic()-start,"source_sha256":hashlib.sha256(SOURCE.read_bytes()).hexdigest(),"limitations":["Counterfactual ASTRO-06 state, not real threat. Impulse is idealized, not a spacecraft or mission design.","Only sampled magnitudes and two local directions; not a global minimum. No guarantee after 2036, no covariance or independent physical validation.","Same Newtonian model at two tolerances; event detection is numerical, not a proof of all-time clearance."]}
    (out/"defense_result.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    return result

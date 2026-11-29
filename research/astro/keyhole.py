"""ASTRO-05: bounded N-body sensitivity scan, not a certified impact assessment."""
import csv
import datetime as dt
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile
import time
from .solar import BODIES,horizons,norm,sub,events

SOURCE=Path(__file__).with_name("keyhole.cpp")
EPOCH="2029-04-01"
def seconds_at(date):
    return (dt.date.fromisoformat(date)-dt.date.fromisoformat(EPOCH)).days*86400
START,END=seconds_at("2036-01-01"),seconds_at("2037-01-01")
def run(task,out,seconds=600):
    if type(task) is not dict or set(task)-{"span_km","samples"}:raise ValueError("Unknown ASTRO-05 field")
    span=task.get("span_km",4000);count=task.get("samples",41)
    if type(span) not in (int,float) or not math.isfinite(span) or not 1<=span<=20000 or type(count) is not int or not 5<=count<=101 or count%2!=1:raise ValueError("Invalid scan bounds")
    if not math.isfinite(seconds) or not 0<seconds<=600:raise ValueError("Invalid deadline")
    start=time.monotonic()
    def remaining():
        t=seconds-(time.monotonic()-start)
        if t<=0:raise TimeoutError("ASTRO-05 deadline")
        return t
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    states=[];provenance=[]
    for name,code,_ in BODIES:
        s,p=horizons(code,EPOCH,min(30,remaining()))
        if len(s)!=6 or not all(map(math.isfinite,s)):raise ValueError("Invalid JPL state")
        states.append(s);provenance.append({"body":name,**p})
    (out/"initial.json").write_text(json.dumps({"epoch_tdb":EPOCH,"states":states,"provenance":provenance},indent=2))
    direction=sub(states[11][3:],states[0][3:]);length=norm(direction);direction=[v/length for v in direction]
    rows=[];cache={}
    with tempfile.TemporaryDirectory() as tmp:
        tmp=Path(tmp);exe=tmp/"scan";inp=tmp/"input";enc=tmp/"enc.csv"
        subprocess.run(["g++","-std=c++17","-O2",str(SOURCE),"-o",str(exe)],check=True,timeout=remaining(),capture_output=True)
        def evaluate(x,fine=False):
            key=(round(x,10),fine)
            if key in cache:return cache[key]
            st=[s.copy() for s in states]
            for k in range(3):st[11][k]+=x*direction[k]
            inp.write_text(f"{len(BODIES)} 3 11\n"+"\n".join(" ".join(map(str,[b[2],*s])) for b,s in zip(BODIES,st))+"\n")
            proc=subprocess.run([str(exe),str(inp),str(END//86400),str(.002 if fine else .02),str(2 if fine else 4),"/dev/null",str(enc)],timeout=remaining(),capture_output=True,text=True)
            if proc.returncode not in (0,10):raise RuntimeError(proc.stderr[:500])
            ev=events(enc)
            if any(not math.isfinite(v) for e in ev for v in e.values()):raise ValueError("Nonfinite encounter")
            first=min((e for e in ev if e["seconds"]<seconds_at("2029-05-01")),key=lambda e:e["distance_km"],default=None)
            impact=ev[-1] if proc.returncode==10 and ev else None
            target=min((e for e in ev if START<=e["seconds"]<=END),key=lambda e:e["distance_km"],default=None)
            row={"offset_km":x,"fine":fine,"pass2029_km":first["distance_km"] if first else None,"return2036_km":target["distance_km"] if target else None,"return_seconds":target["seconds"] if target else None,"status":"SURFACE_CROSSING_2036" if impact and START<=impact["seconds"]<=END else "EARLIER_SURFACE_CROSSING" if impact else "NO_CROSSING_DETECTED"}
            rows.append(row);cache[key]=row;return row
        grid=[evaluate(-span+2*span*i/(count-1)) for i in range(count)]
        def objective(row):
            return row["return2036_km"] if row["return2036_km"] is not None else math.inf
        candidates=[]
        for i in range(1,count-1):
            if objective(grid[i])<objective(grid[i-1]) and objective(grid[i])<objective(grid[i+1]):
                candidates.append(i)
        refined=[]
        for i in sorted(candidates,key=lambda j:objective(grid[j]))[:3]:
            a,b=grid[i-1]["offset_km"],grid[i+1]["offset_km"]
            for _ in range(20):
                l=(2*a+b)/3;r=(a+2*b)/3
                if objective(evaluate(l))<objective(evaluate(r)):b=r
                else:a=l
            x=(a+b)/2
            coarse=evaluate(x);fine=evaluate(x,True)
            refined.append({"coarse":coarse,"fine":fine,"distance_difference_km":abs(objective(coarse)-objective(fine)) if math.isfinite(objective(coarse)) and math.isfinite(objective(fine)) else None})
        nominal=evaluate(0,True)
    with (out/"scan.csv").open("w") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    # SVG, log y-axis, raw coarse-grid samples and Earth radius.
    valid=[r for r in grid if r["return2036_km"] is not None]
    if valid:
        ymin=math.log10(1000);ymax=max(math.log10(max(r["return2036_km"],1000)) for r in valid)+.15
        def X(x):return 85+760*(x+span)/(2*span)
        def Y(y):return 430-350*(math.log10(max(y,1000))-ymin)/(ymax-ymin)
        svg=['<svg xmlns="http://www.w3.org/2000/svg" width="900" height="500" viewBox="0 0 900 500"><rect width="900" height="500" fill="white"/><g font-family="sans-serif" fill="#172538"><text x="85" y="30" font-size="21">ASTRO-05 | 2036 Earth approach sensitivity</text><text x="85" y="53" font-size="13">Hypothetical initial position offsets; not a probability map</text>']
        for exp in range(3,int(ymax)+1):
            y=Y(10**exp);svg.append(f'<path d="M85 {y} H845" stroke="#ddd"/><text x="78" y="{y+4}" font-size="12" text-anchor="end">10^{exp}</text>')
        y=Y(6371);svg.append(f'<path d="M85 {y} H845" stroke="#c33" stroke-dasharray="6 4"/><text x="840" y="{y-7}" font-size="12" text-anchor="end">Earth radius</text>')
        for r in valid:
            svg.append(f'<circle cx="{X(r["offset_km"])}" cy="{Y(r["return2036_km"])}" r="3.5" fill="#2367b2"/>')
        for item in refined:
            r=item["fine"]
            if r["return2036_km"] is not None:svg.append(f'<circle cx="{X(r["offset_km"])}" cy="{Y(r["return2036_km"])}" r="6" fill="none" stroke="#d27a19" stroke-width="2"/>')
        for i in range(5):
            x=-span+span*i/2;svg.append(f'<text x="{X(x)}" y="452" text-anchor="middle" font-size="12">{x:g}</text>')
        svg.append('<text x="465" y="482" text-anchor="middle" font-size="14">Initial along-track displacement (km)</text><text x="18" y="260" transform="rotate(-90 18 260)" text-anchor="middle" font-size="14">Geocentric distance (km, log scale)</text></g></svg>')
        (out/"keyhole.svg").write_text("".join(svg))
    result={"module":"ASTRO-05","job_state":"COMPLETED","verdict":"RESEARCH_ONLY","physical_validation":False,"claims":[],"memory":{"write":"NOT_STORED"},"source":"JPL_HORIZONS","epoch_tdb":EPOCH,"grid":grid,"refined":refined,"nominal":nominal,"evaluations":len(rows),"elapsed_s":time.monotonic()-start,"source_sha256":hashlib.sha256(SOURCE.read_bytes()).hexdigest(),"limitations":["One-dimensional hypothetical along-track position perturbation at epoch, no covariance; not a b-plane coordinate","Finite coarse grid and local refinement may miss narrow keyholes; no exhaustive guarantee or certified width","Surface crossing is a numerical indicator only; no PPN, J2, Yarkovsky or independent ephemeris validation"]}
    (out/"keyhole_result.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    return result

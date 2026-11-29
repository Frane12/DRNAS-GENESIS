"""ASTRO-06: 2-D initial-position atlas with osculating incoming B-plane diagnostics."""
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile
import time
from .solar import BODIES,horizons,norm,sub,cross,events
from .keyhole import EPOCH,START,END,seconds_at
SOURCE=Path(__file__).with_name("atlas.cpp")
MU=BODIES[3][2]

def dot(a,b):return sum(x*y for x,y in zip(a,b))
def mul(a,k):return [x*k for x in a]
def add(a,b):return [x+y for x,y in zip(a,b)]
def unit(a):
    n=norm(a)
    if not n>0:raise ValueError("Degenerate vector")
    return mul(a,1/n)
def incoming_b(r,v):
    """Osculating two-body incoming asymptote at a finite reference sphere."""
    h=cross(r,v)
    vinf2=dot(v,v)-2*MU/norm(r)
    evec=sub(mul(cross(v,h),1/MU),unit(r));e=norm(evec)
    if vinf2<=0 or e<=1:return None
    p=unit(evec);q=cross(unit(h),p)
    s=unit(add(p,mul(q,math.sqrt(e*e-1))))
    b=mul(cross(s,h),1/math.sqrt(vinf2))
    return s,b
def axes(s):
    z=[0,0,1] if abs(s[2])<.95 else [1,0,0]
    t=unit(cross(s,z));return t,cross(s,t)
def write_plot(path,rows,nominal):
    good=[r for r in rows if r["b_x_km"] is not None and r["b_y_km"] is not None and r["return2036_km"] is not None]
    if not good:return
    xs=[r["b_x_km"] for r in good];ys=[r["b_y_km"] for r in good]
    x0,x1=min(xs),max(xs);y0,y1=min(ys),max(ys)
    dx=max(x1-x0,1);dy=max(y1-y0,1)
    def X(x):return 100+690*(x-x0)/dx
    def Y(y):return 480-390*(y-y0)/dy
    svg=['<svg xmlns="http://www.w3.org/2000/svg" width="900" height="560" viewBox="0 0 900 560"><rect width="900" height="560" fill="#fff"/><g font-family="sans-serif" fill="#14263b"><text x="100" y="30" font-size="23">ASTRO-06 | Osculating B-plane atlas</text><text x="100" y="56" font-size="13">Hypothetical states, sampled points only; not a probability map</text>']
    for i in range(5):
        x=100+690*i/4;y=480-390*i/4
        svg.append(f'<path d="M{x} 90 V480 M100 {y} H790" stroke="#e4e8ed"/><text x="{x}" y="501" text-anchor="middle" font-size="11">{x0+dx*i/4:.0f}</text><text x="92" y="{y+4}" text-anchor="end" font-size="11">{y0+dy*i/4:.0f}</text>')
    for r in good:
        d=r["return2036_km"];t=max(0,min(1,(math.log10(max(d,6371))-math.log10(6371))/(8.6-math.log10(6371))))
        c=f'hsl({20+215*t:.0f},75%,{45+10*t:.0f}%)'
        impact=r["status"]=="CROSSING_2036"
        rim='stroke="black"' if impact else ""
        svg.append(f'<circle cx="{X(r["b_x_km"]):.3f}" cy="{Y(r["b_y_km"]):.3f}" r="{4 if impact else 2.6}" fill="{c}" {rim}/>')
    if nominal["b_x_km"] is not None:
        x=X(nominal["b_x_km"]);y=Y(nominal["b_y_km"]);svg.append(f'<path d="M{x-7} {y} H{x+7} M{x} {y-7} V{y+7}" stroke="#111" stroke-width="2"/>')
    svg.append('<text x="445" y="530" text-anchor="middle" font-size="14">B_T (km, nominal axes)</text><text x="20" y="285" transform="rotate(-90 20 285)" text-anchor="middle" font-size="14">B_R (km, nominal axes)</text><text x="100" y="548" font-size="11">Warm: smaller 2036 distance; black rim: model surface crossing; cross: nominal.</text></g></svg>')
    path.write_text("".join(svg))

def run(task,out,seconds=600):
    if type(task) is not dict or set(task)-{"budget","levels"}:raise ValueError("Unknown ASTRO-06 field")
    budget=task.get("budget",360);levels=task.get("levels",5)
    if type(budget) is not int or not 225<=budget<=1500 or type(levels) is not int or not 1<=levels<=8:raise ValueError("Invalid atlas bounds")
    if not math.isfinite(seconds) or not 0<seconds<=600:raise ValueError("Invalid deadline")
    start=time.monotonic()
    def remaining():
        t=seconds-(time.monotonic()-start)
        if t<=0:raise TimeoutError("ASTRO-06 deadline")
        return t
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    states=[];provenance=[]
    for name,code,_ in BODIES:
        s,p=horizons(code,EPOCH,min(30,remaining()))
        if len(s)!=6 or not all(map(math.isfinite,s)):raise ValueError("Invalid JPL state")
        states.append(s);provenance.append({"body":name,**p})
    (out/"initial.json").write_text(json.dumps({"epoch_tdb":EPOCH,"states":states,"provenance":provenance},indent=2))
    along=unit(sub(states[11][3:],states[0][3:]))
    normal=unit(cross(sub(states[11][:3],states[0][:3]),along))
    rows=[];cache={};fixed=None
    with tempfile.TemporaryDirectory() as tmp:
        tmp=Path(tmp);exe=tmp/"atlas";inp=tmp/"state";enc=tmp/"events.csv"
        subprocess.run(["g++","-std=c++17","-O2",str(SOURCE),"-o",str(exe)],check=True,timeout=remaining(),capture_output=True)
        def evaluate(x,y,fine=False):
            nonlocal fixed
            key=(round(x,8),round(y,8),fine)
            if key in cache:return cache[key]
            st=[s.copy() for s in states]
            for k in range(3):st[11][k]+=x*along[k]+y*normal[k]
            inp.write_text(f"{len(BODIES)} 3 11\n"+"\n".join(" ".join(map(str,[b[2],*s])) for b,s in zip(BODIES,st))+"\n")
            proc=subprocess.run([str(exe),str(inp),str(END//86400),str(.002 if fine else .02),str(2 if fine else 4),"/dev/null",str(enc)],timeout=remaining(),capture_output=True,text=True)
            if proc.returncode not in (0,10):raise RuntimeError(proc.stderr[:500])
            ev=events(enc)
            if any(not math.isfinite(v) for e in ev for v in e.values()):raise ValueError("Nonfinite encounter")
            imp=ev[-1] if proc.returncode==10 and ev else None
            event=min((e for e in ev if START<=e["seconds"]<=END),key=lambda e:e["distance_km"],default=None)
            bx=by=None
            for line in proc.stdout.splitlines():
                if line.startswith("BSTATE "):
                    data=list(map(float,line.split()[1:]))
                    if len(data)!=7 or not all(map(math.isfinite,data)) or abs(norm(data[1:4])-250000)>1e-3:raise ValueError("Invalid incoming sphere state")
                    if data[0]<seconds_at("2029-05-01"):
                        br=incoming_b(data[1:4],data[4:7])
                        if br:
                            s,b=br
                            if fixed is None:
                                if x!=0 or y!=0:raise ValueError("Nominal axes must be initialized first")
                                fixed=axes(s)
                            bx,by=(dot(b,a) for a in fixed)
                    break
            row={"along_km":x,"normal_km":y,"fine":fine,"b_x_km":bx,"b_y_km":by,"return2036_km":event["distance_km"] if event else None,"return_seconds":event["seconds"] if event else None,"status":"CROSSING_2036" if imp and START<=imp["seconds"]<=END else "EARLY_CROSSING" if imp else "NO_CROSSING_DETECTED"}
            cache[key]=row;rows.append(row);return row
        nominal=evaluate(0,0,True)
        if fixed is None:raise ValueError("Nominal incoming B-plane not available")
        def score(r):return r["return2036_km"] if r["return2036_km"] is not None else math.inf
        xs=[-4000+500*i for i in range(17)];ys=[-1500+250*i for i in range(13)]
        grid=[evaluate(x,y) for x in xs for y in ys]
        cells=[(xs[i],xs[i+1],ys[j],ys[j+1]) for i in range(16) for j in range(12)]
        def corners(c):
            a,b,d,e=c;return [evaluate(x,y) for x in (a,b) for y in (d,e)]
        # Adaptive sampling: prioritize cells with low corner distance. Not exhaustive.
        for level in range(levels):
            cells.sort(key=lambda c:min(map(score,corners(c))))
            new=[]
            for a,b,d,e in cells[:5]:
                if len(rows)+6>budget-8:break
                m=(a+b)/2;n=(d+e)/2
                for x,y in ((m,d),(m,e),(a,n),(b,n),(m,n)):evaluate(x,y)
                new.extend(((a,m,d,n),(m,b,d,n),(a,m,n,e),(m,b,n,e)))
            if not new:break
            cells=new
        # ASTRO-05 known 1D candidate is a declared positive control, not a new discovery.
        control=evaluate(1386.5270831811322,0,True)
        coarse=sorted((r for r in rows if not r["fine"] and r["return2036_km"] is not None),key=score)
        checks=[]
        for r in coarse[:6]:
            f=evaluate(r["along_km"],r["normal_km"],True)
            checks.append({"coarse":r,"fine":f,"status_agreement":r["status"]==f["status"]})
    with (out/"atlas.csv").open("w") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    write_plot(out/"atlas.svg",rows,nominal)
    result={"module":"ASTRO-06","job_state":"COMPLETED","verdict":"RESEARCH_ONLY","physical_validation":False,"claims":[],"memory":{"write":"NOT_STORED"},"source":"JPL_HORIZONS","epoch_tdb":EPOCH,"evaluations":len(rows),"base_grid":len(grid),"nominal":nominal,"prior_ASTRO05_control":control,"candidate_checks":checks,"coarse_crossing_count":sum(r["status"]=="CROSSING_2036" and not r["fine"] for r in rows),"fine_crossing_count":sum(r["status"]=="CROSSING_2036" and r["fine"] for r in rows),"bplane_sample_count":sum(r["b_x_km"] is not None for r in rows),"elapsed_s":time.monotonic()-start,"source_sha256":hashlib.sha256(SOURCE.read_bytes()).hexdigest(),"limitations":["Two-dimensional initial position slice, fixed velocities, no covariance. B coordinates are projected osculating two-body asymptotes at 250000 km, not an exact N-body B-plane parameterization.","Adaptive finite sampling may miss narrow features; no width or probability certified.","Same integrator at two tolerances, no independent physical validation; no PPN, J2 or Yarkovsky."]}
    (out/"atlas_result.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    return result

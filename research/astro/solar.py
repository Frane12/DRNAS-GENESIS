"""ASTRO-02: JPL state acquisition, bounded N-body execution and independent diagnostics."""
import csv
import datetime as dt
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile
import time
import urllib.parse
import urllib.request

SOURCE=Path(__file__).with_name("solar.cpp")
# DE440 GM km^3/s^2; outer planet system barycentres include moons, avoiding double counting.
BODIES=[("Sun","10",132712440041.279419),("Mercury","199",22031.868551),("Venus","299",324858.592),("Earth","399",398600.435507),("Moon","301",4902.800118),("Mars system","4",42828.375816),("Jupiter system","5",126712764.1),("Saturn system","6",37940584.8418),("Uranus system","7",5794556.4),("Neptune system","8",6836527.10058),("Pluto system","9",975.5),("Apophis","99942;",0.)]
API="https://ssd.jpl.nasa.gov/api/horizons.api"
def jd(date):
    return (dt.date.fromisoformat(date)-dt.date(2000,1,1)).days+2451544.5

def horizons(code,epoch,timeout):
    q={"format":"json","COMMAND":"'"+code+"'","OBJ_DATA":"NO","MAKE_EPHEM":"YES","EPHEM_TYPE":"VECTORS","CENTER":"'500@0'","TLIST":str(jd(epoch)),"REF_SYSTEM":"ICRF","REF_PLANE":"FRAME","OUT_UNITS":"KM-S","VEC_TABLE":"2","VEC_CORR":"NONE","CSV_FORMAT":"YES"}
    url=API+"?"+urllib.parse.urlencode(q)
    with urllib.request.urlopen(url,timeout=timeout) as response:
        raw=response.read(2_000_000)
    obj=json.loads(raw)
    if obj.get("error"):raise ValueError(obj["error"])
    block=obj["result"].split("$$SOE",1)[1].split("$$EOE",1)[0].strip()
    rows=list(csv.reader(block.splitlines()))
    if len(rows)!=1 or abs(float(rows[0][0])-jd(epoch))>1e-8:raise ValueError("Unexpected JPL epoch")
    state=[float(x) for x in rows[0][2:8]]
    return state,{"url":url,"response_sha256":hashlib.sha256(raw).hexdigest(),"raw":obj}

def norm(v):return math.sqrt(sum(x*x for x in v))
def sub(a,b):return [x-y for x,y in zip(a,b)]
def cross(a,b):return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
def invariants(states):
    energy=0.;ang=[0.]*3;mom=[0.]*3
    for i,(_,_,m) in enumerate(BODIES):
        if not m:continue
        r,v=states[i][:3],states[i][3:]
        energy+=0.5*m*norm(v)**2
        for k,x in enumerate(cross(r,v)):ang[k]+=m*x
        for k in range(3):mom[k]+=m*v[k]
        for j in range(i):
            energy-=m*BODIES[j][2]/norm(sub(r,states[j][:3]))
    return energy,ang,mom

def read_track(path):
    samples={}
    with path.open() as f:
        for row in csv.DictReader(f):
            t=float(row["seconds"]);i=int(row["index"])
            samples.setdefault(t,{})[i]=[float(row[k]) for k in ("x","y","z","vx","vy","vz")]
    if not samples or any(set(x)!=set(range(len(BODIES))) for x in samples.values()):raise ValueError("Incomplete output")
    if any(not math.isfinite(v) for s in samples.values() for b in s.values() for v in b):raise ValueError("Nonfinite trajectory")
    return samples
def events(path):
    with path.open() as f:return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]
def run(task,out,seconds=300):
    if type(task) is not dict or set(task)-{"epoch","days","states"}:raise ValueError("Unknown ASTRO-02 field")
    epoch=task.get("epoch","2029-04-01");days=task.get("days",2922)
    if type(epoch) is not str or not 2451544.5<=jd(epoch)<=2488069.5:raise ValueError("Epoch outside 2000–2100")
    if type(days) is not int or not 1<=days<=36525:raise ValueError("days must be 1..36525")
    if not math.isfinite(seconds) or not 0<seconds<=600:raise ValueError("Invalid deadline")
    start=time.monotonic()
    def remaining():
        t=seconds-(time.monotonic()-start)
        if t<=0:raise TimeoutError("ASTRO-02 deadline")
        return t
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    states=task.get("states");provenance=[]
    source="USER_SUPPLIED_UNVERIFIED"
    if states is None:
        states=[];source="JPL_HORIZONS"
        for name,code,_ in BODIES:
            s,p=horizons(code,epoch,min(30,remaining()));states.append(s);provenance.append({"body":name,**p})
    if type(states) is not list or len(states)!=len(BODIES) or any(type(s) is not list or len(s)!=6 or any(type(v) not in (int,float) or not math.isfinite(v) for v in s) for s in states):raise ValueError("Expected twelve finite six-component state vectors")
    if any(norm(sub(states[i][:3],states[j][:3]))<=1 for i in range(len(states)) for j in range(i)):raise ValueError("Coincident initial states")
    initial={"epoch_tdb":epoch,"frame":"ICRF barycentric geometric KM-S","source":source,"bodies":[{"name":b[0],"id":b[1],"gm":b[2],"state":s} for b,s in zip(BODIES,states)],"provenance":provenance}
    (out/"solar_initial.json").write_text(json.dumps(initial,indent=2,allow_nan=False))
    with tempfile.TemporaryDirectory() as tmp:
        tmp=Path(tmp);exe=tmp/"solar";inp=tmp/"state.txt"
        inp.write_text(f"{len(BODIES)} 3 11\n"+"\n".join(" ".join(map(str,[b[2],*s])) for b,s in zip(BODIES,states))+"\n")
        subprocess.run(["g++","-std=c++17","-O2","-Wall","-Wextra",str(SOURCE),"-o",str(exe)],check=True,timeout=remaining(),capture_output=True)
        runs=[]
        for tag,tol,h in (("coarse",0.02,4),("fine",0.002,2)):
            track=out/f"solar_{tag}.csv";enc=out/f"solar_{tag}_encounters.csv"
            stats=subprocess.run([str(exe),str(inp),str(days),str(tol),str(h),str(track),str(enc)],check=True,timeout=remaining(),capture_output=True,text=True)
            samples=read_track(track)
            if set(samples)!=set(float(i*86400) for i in range(days+1)):raise ValueError("Missing daily sample")
            runs.append((samples,events(enc),stats.stdout.strip()))
    coarse,ce,cs=runs[0];fine,fe,fs=runs[1]
    e0,l0,p0=invariants(fine[0.])
    energy=max(abs(invariants(s)[0]-e0)/abs(e0) for s in fine.values())
    angular=max(norm(sub(invariants(s)[1],l0))/norm(l0) for s in fine.values())
    momentum=max(norm(sub(invariants(s)[2],p0)) for s in fine.values())
    momentum_scale=sum(b[2]*norm(s[3:]) for b,s in zip(BODIES,states))
    diff=max(norm(sub(sub(fine[t][11][:3],fine[t][3][:3]),sub(coarse[t][11][:3],coarse[t][3][:3]))) for t in fine)
    matched=[]
    for event in fe:
        if ce:
            other=min(ce,key=lambda x:abs(x["seconds"]-event["seconds"]))
            matched.append({**event,"time_difference_s":abs(event["seconds"]-other["seconds"]),"distance_difference_km":abs(event["distance_km"]-other["distance_km"])})
    numerical=energy<1e-7 and angular<1e-7 and momentum/momentum_scale<1e-7 and diff<100 and len(fe)==len(ce) and all(x["time_difference_s"]<120 and x["distance_difference_km"]<100 for x in matched)
    result={"module":"ASTRO-02","job_state":"COMPLETED","verdict":"RESEARCH_ONLY","physical_validation":False,"claims":[],"memory":{"write":"NOT_STORED"},"source":source,"epoch_tdb":epoch,"days":days,"source_sha256":hashlib.sha256(SOURCE.read_bytes()).hexdigest(),"integrator":"Adaptive RK4 step doubling with Richardson correction; two tolerances","coarse_steps":cs,"fine_steps":fs,"diagnostics":{"energy_relative_max":energy,"angular_momentum_relative_max":angular,"momentum_relative_max":momentum/momentum_scale,"earth_asteroid_daily_convergence_km":diff,"encounter_counts":[len(ce),len(fe)],"numerical_gate":numerical},"encounters":matched,"limitations":["Newtonian point masses; no relativistic PPN, Earth J2, Yarkovsky, asteroid covariance or separate outer moons","Initial JPL states are not an independent validation of propagated trajectory","No operational impact probability, no certified keyhole width; event interpolation and convergence bounds are empirical"]}
    (out/"solar_result.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    return result

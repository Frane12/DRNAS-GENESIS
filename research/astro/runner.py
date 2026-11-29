"""ASTRO-01 runner: bounded C++ research output, no certified physical claim."""
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import subprocess
import tempfile
import time

SOURCE = Path(__file__).with_name("astro01.cpp")
DEFAULT = {"incoming_angle_deg": 54.0, "b_min_km": 40000.0, "b_max_km": 60000.0, "years": 20}

def run(task, out, seconds=60):
    if type(task) is not dict or set(task)-set(DEFAULT):
        raise ValueError("Unknown ASTRO-01 field")
    p = {**DEFAULT, **task}
    for key, value in p.items():
        if type(value) not in (int,float) or not math.isfinite(value):
            raise ValueError("Invalid numeric ASTRO-01 input")
    if type(p["years"]) is not int or not 1 <= p["years"] <= 50:
        raise ValueError("years must be integer 1..50")
    if not 0 <= p["incoming_angle_deg"] <= 180 or not 10000 <= p["b_min_km"] < p["b_max_km"] <= 1000000:
        raise ValueError("Geometry outside model bounds")
    if not math.isfinite(seconds) or not 0 < seconds <= 600:
        raise ValueError("Invalid shared deadline")
    start = time.monotonic()
    def remaining():
        return max(0.001, seconds-(time.monotonic()-start))
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/"astro01"
        subprocess.run(["g++","-std=c++17","-O2","-Wall","-Wextra",str(SOURCE),"-o",str(exe)],check=True,timeout=remaining(),capture_output=True)
        raw = subprocess.run([str(exe),str(p["incoming_angle_deg"]),str(p["b_min_km"]),str(p["b_max_km"]),str(p["years"])],check=True,timeout=remaining(),capture_output=True,text=True).stdout
    rows = []
    for row in csv.DictReader(io.StringIO(raw)):
        d = {k:float(v) for k,v in row.items()}
        k,j = int(d["earth_years"]),int(d["asteroid_revolutions"])
        b = d["center_b_km"]
        # Independent Kepler period from the scattering-energy relation.
        mu,earth,au,u = 1.32712440018e11,398600.4418,149597870.7,5.84
        ve = math.sqrt(mu/au)
        angle = math.radians(p["incoming_angle_deg"])+2*math.atan(earth/(b*u*u))
        v2 = ve*ve+u*u+2*ve*u*math.cos(angle)
        a = 1/(2/au-v2/mu)
        period = (a/au)**1.5
        if not all(map(math.isfinite,d.values())) or math.gcd(k,j)!=1 or not 1<=k<=p["years"] or abs(period-k/j)>1e-10 or abs(d["period_years"]-period)>1e-10 or not p["b_min_km"]<=d["edge_left_km"]<b<d["edge_right_km"]<=p["b_max_km"] or abs(d["width_km"]-(d["edge_right_km"]-d["edge_left_km"]))>1e-7 or d["center_miss_km"]>0.01:
            raise ValueError("Independent ASTRO-01 consistency check failed")
        rows.append(d)
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    path=out/"astro01_candidates.csv";path.write_text(raw,encoding="utf-8")
    result={"job_state":"COMPLETED","verdict":"RESEARCH_ONLY","claims":[],"physical_validation":False,
        "memory":{"write":"NOT_STORED"},"module":"ASTRO-01","input":p,"candidates":rows,
        "checks":"Kepler energy, rational period, interval consistency and center residual; not a formal certificate",
        "source_sha256":hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
        "output_sha256":hashlib.sha256(raw.encode()).hexdigest(),
        "limitations":["Planar patched conics, circular Earth, instantaneous encounter, fixed incoming speed; no ephemeris, Moon, other planets or Yarkovsky","Search only reduced integer-year resonances inside bounded range; not exhaustive for real trajectories","Width uses approximate gravitational focusing and local closest approach; not an impact prediction","Default incoming angle rounded from a historical illustrative geometry; not fitted to modern Apophis orbit"]}
    (out/"astro01.json").write_text(json.dumps(result,indent=2,allow_nan=False),encoding="utf-8")
    return result

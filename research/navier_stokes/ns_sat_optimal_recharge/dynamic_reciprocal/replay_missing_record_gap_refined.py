"""Actual missing .0384→.045 replay from saved native N96 state, original adaptive RK4."""
import json,sys,hashlib,math,argparse
from pathlib import Path
import numpy as np
import evolve_raw as R
src=Path("segment3/N96_dt0.0001.npz")
meta=json.loads(src.with_suffix(".json").read_text())
assert abs(meta["accepted"]-.0384)<1e-12 and meta["steps"]==624 and abs(meta["recordM"]-1847.8174744057699)<1e-9
with np.load(src) as z:
    u0=z["u"];t=float(z["t"]);assert abs(t-.0384)<1e-12 and int(z["n"])==96 and float(z["nu"])==1e-8
g0=R.Grid(96);g=R.Grid(128);u=R.embed(u0,g0,g);del u0
cut=128//3-1;mask=g.k2<=cut**2;tail=g.k2>=(.8*cut)**2
parser=argparse.ArgumentParser();parser.add_argument('--dt',type=float,required=True);args=parser.parse_args();dt=args.dt;assert dt in (.000075,.0000375)
T=.045;gate=1e-4;steps=624;M=meta["recordM"];nextobs=(np.floor(t/.001+1e-9)+1)*.001
def tail_ratio(x):
    spec=np.sum(abs(x)**2,axis=0)*g.k2**2;return float(spec[tail].sum()/max(spec.sum(),1e-300))
def rhs(x):return mask*(g.nonlinear(x)-R.nu*g.k2*x)
rows=[]
def record(h):
    global M
    E,Z,D=R.energy(u,g);M=max(M,Z);A=D/R.nu;QJ=2*50.005008**2*A/(M*E*1348.250064)
    rows.append(dict(t=t,step=steps,h=h,E=E,Z=Z,A=A,QJ=QJ,OmegaJ=QJ>.5,M_discrete_replay=M,tail=tail_ratio(u),field_sha=hashlib.sha256(u.tobytes()).hexdigest()))
record(0.)
reason="target"
while t<T-1e-15:
    vbound=float(np.sum(np.sqrt(np.sum(abs(u)**2,axis=0))))
    h=min(dt,T-t,max(nextobs-t,1e-14),.2/(cut*max(vbound,1e-30)))
    k1=rhs(u);v2=u+.5*h*k1
    if tail_ratio(v2)>gate:reason="stage2 tail";break
    k2=rhs(v2);v3=u+.5*h*k2
    if tail_ratio(v3)>gate:reason="stage3 tail";break
    k3=rhs(v3);v4=u+h*k3
    if tail_ratio(v4)>gate:reason="stage4 tail";break
    k4=rhs(v4);un=u+h/6*(k1+2*k2+2*k3+k4)
    if tail_ratio(un)>gate:reason="endpoint tail";break
    u=un;t+=h;steps+=1;record(h)
    if t+1e-12>=nextobs:nextobs+=.001
    if not np.isfinite(u).all():reason="nonfinite";break
# Actual original snapshot from immutable committed pieces, not interpolated.
parts=sorted(Path("raw_segment4").glob("N128_dt0.00015_snapshot_677.npz.part*"));assert len(parts)==3
p=Path("native_original_t045.npz")
with p.open("wb") as f:
    for part in parts:f.write(part.read_bytes())
with p.open("rb") as f:digest=hashlib.file_digest(f,"sha256").hexdigest()
assert digest=="b0dffbdc5c6df5fe1b78c769a24f92ecd1476acd22221994ba2c713c6478577c"
with np.load(p) as z:u_native=z["u"];tn=float(z["t"])
mx=max(rows,key=lambda a:a['Z']);rec_steps=[(a,b) for a,b in zip(rows,rows[1:]) if b['M_discrete_replay']>a['M_discrete_replay']]
out=dict(reason=reason,accepted=t,steps=steps,accepted_steps=steps-624,dt_cap=dt,h_min=min(a['h'] for a in rows[1:]),h_max=max(a['h'] for a in rows[1:]),maxZ=mx['Z'],time_maxZ=mx['t'],min_QJ=min(a['QJ'] for a in rows),record_steps=len(rec_steps),record_gate_failures=sum(b['QJ']<1-1e-10 for a,b in rec_steps),rows=rows,native_archive_sha=digest,native_t=tn)
if abs(t-tn)<1e-12:
    diff=u-u_native;out.update(field_bitwise=np.array_equal(u,u_native),native_field_sha=hashlib.sha256(u_native.tobytes()).hexdigest(),replay_field_sha=hashlib.sha256(u.tobytes()).hexdigest(),H1_coeff=float(np.sqrt(np.sum((1+g.k2)*abs(diff)**2))),homogeneous_H2_relative=float(np.linalg.norm(diff*g.k2)/np.linalg.norm(u_native*g.k2)),Z_native=R.energy(u_native,g)[1],Z_replay=R.energy(u,g)[1],E_native=R.energy(u_native,g)[0],E_replay=R.energy(u,g)[0],M_replay=M)
Path("missing_record_gap_refined.json").write_text(json.dumps(out,indent=2));print("MISSING_RECORD_GAP_REFINED",json.dumps({k:v for k,v in out.items() if k!="rows"}),flush=True)

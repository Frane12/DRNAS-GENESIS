"""Use independently certified last-slab H2/H3 smoothing radii; no source sign invention."""
import json,math,hashlib,sys
from fractions import Fraction as F
from pathlib import Path
sys.set_int_max_str_digits(0);S=10**14
def dec(x):
    if isinstance(x,dict):
        if set(x)=={"exact","preview"}:return F(x["exact"])
        return {k:dec(v) for k,v in x.items()}
    if isinstance(x,list):return [dec(v) for v in x]
    return x
def enc(x):
    if isinstance(x,F):return {"exact":str(x),"preview":float(x)}
    if isinstance(x,dict):return {k:enc(v) for k,v in x.items()}
    if isinstance(x,list):return [enc(v) for v in x]
    return x
def sqrtb(x):
    a=math.isqrt(x.numerator*S*S//x.denominator);lo=F(a,S);hi=lo if lo*lo==x else F(a+1,S);return lo,hi
def sqnorm(d,m,j):
    return F(sum((sum(k*k for k in key)**j)*sum(v*v for v in val) for key,val in m.items()),d*d)
z=json.loads(next(Path("parent").rglob("*.checkpoint.json")).read_text());digest=z.pop("payload_sha256")
assert hashlib.sha256(json.dumps(z,sort_keys=True,separators=(",",":")).encode()).hexdigest()==digest=="5e8d6887a6cacec92108d3fb46e384b4cbf1bcb7c040f2322d00ffd37c51aab7"
d=int(z["denominator"]);m={tuple(k):tuple(int(v) for v in row) for k,row in z["coefficients"]};Aend=sqnorm(d,m,2);Bend=sqnorm(d,m,3)
s=dec(z["accepted_state"]["segments"][-1]);prev=dec(z["accepted_state"]["segments"][-2]);assert s["segment"]==28 and s["start"]==F(181,1000) and s["end"]==F(183,1000)
# Last segment retained keys include prior U and N0 support <=2*prior Linf cutoff.
# All time coefficients and heat tail share these keys. Euclidean radius ≤4*Kprev.
Kprev=prev["change"]["K"];Ksupport=4*Kprev
h=s["end"]-s["start"];data=s["data"];poly=data["M0l1"][2];tail=data["tail_remainder_coeff"][2];j1=s["change"]["J1"]
a0,a1=sqrtb(Aend);b0,b1=sqrtb(Bend)
old=dec(json.loads(next(Path("gate").rglob("p4_certified_H1_gate_audit.json")).read_text()));assert old["segment_count"]==29 and old["slab_count"]==1830
out=[]
for x in old["slabs"]:
    if x["start"]<F(182,1000):continue
    a=x["start"]-s["start"];b=x["end"]-s["start"]
    # terminal center displacement in H2; polynomial endpoint exactly rounded,
    # heat correction at s separately bounded; recenter grad jump upgraded using finite support.
    D2=sum(v*(h**j-a**j) for j,v in enumerate(poly) if j>=1)+tail*b**(data["degree"]+1)+Ksupport*j1
    # actual certified smoothing radius; use conservative post-recenter enlarged radius at endpoint.
    err2=F("0.050000002");Alo=max(x["A_actual_lower"],max(F(0),a0-D2-err2)**2);Ahi=(a1+D2+err2)**2
    mlo=Alo/x["Zhi"];mhi=Ahi/x["Zlo"];c_lo=x["c_lo"];c_hi=x["c_hi"];dlo=max(F(0),mlo-c_hi);dhi=mhi-c_lo
    qlo=max(x["QJ_lower"],2*old["E0"]**2*Alo/(x["Mhi"]*x["Ehi"]*old["Z0"]))
    row=dict(start=x["start"],end=x["end"],Alo=Alo,Ahi=Ahi,mlo=mlo,mhi=mhi,Delta_lo=dlo,Delta_hi=dhi,delta_rel_lo=dlo/mhi,delta_rel_hi=min(F(1),dhi/mlo),QJ_lower=qlo,OmegaJ_lower_certified=qlo>F(1,2),H2_center_displacement=D2)
    if x["start"]>=F(365,2000):
        D3=Ksupport*D2;err3=F("200.0000001")
        Blo=max(F(0),b0-D3-err3)**2;Bhi=(b1+D3+err3)**2
        Vlo=max(F(0),Blo/Ahi-mhi);Vhi=max(F(0),Bhi/Alo-mlo)
        # Loose finite non-signed bounds from certified H3; no direction or critical-cost inference.
        Uinf=13*sqrtb(sqrtb(x["Zhi"]*Ahi)[1])[1]
        gradUinf=13*sqrtb(sqrtb(Ahi*Bhi)[1])[1]
        f_upper=4*Uinf*sqrtb(Ahi)[1];r_upper=sqrtb(Bhi)[1]
        CN_abs=f_upper*r_upper/Alo
        row.update(Blo=Blo,Bhi=Bhi,Vlo=Vlo,Vhi=Vhi,v_rel_lo=Vlo/mhi,v_rel_hi=Vhi/mlo,C_N_abs_upper=CN_abs,G_A_over_A_abs_upper=CN_abs+gradUinf,H3_center_displacement=D3,source_sign="unknown")
    else:row["source_sign"]="unknown; no H3 radius on this slab"
    out.append(row)
assert len(out)==10
res=dict(scope="periodic last slab only, independent H2/H3 radii from committed exact smoothing 75b03a928c85be60a168a7384b3c76dd99f0999f",center_A=Aend,center_B=Bend,Kprev=Kprev,Ksupport_bound=Ksupport,slabs=out)
Path("p4_last_slab_higher_moment_bounds.json").write_text(json.dumps(enc(res),indent=2));print("P4_LAST_SLAB_HIGHER_BOUNDS",json.dumps(enc(res)),flush=True)

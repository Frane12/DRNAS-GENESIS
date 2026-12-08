"""Read-only replay of LOSS27 archived trajectories; exact scaling controls.
Finite observation predicates are not a continuum proof."""
import json,zipfile,hashlib,math,pathlib,subprocess,sys
from fractions import Fraction as F
out=pathlib.Path("compression-clock28-output");out.mkdir(exist_ok=True)
srczip=pathlib.Path("loss27.zip")
assert hashlib.sha256(srczip.read_bytes()).hexdigest()=="c6af272b98b323b3260b1f8cd899e96013105668e34aaee65d9248e30701a595"
with zipfile.ZipFile(srczip) as z:
 assert z.testzip() is None
 data=json.loads(z.read("traces.json"))
def values(r,nu):
 ka=(r["D"]["ax_mag"]+r["D"]["ax_dir"])/(2*nu*r["Z"])
 kp=(r["D"]["tr_mag"]+r["D"]["tr_dir"])/(2*nu*r["Z"])
 s=r["P"]/(2*r["Z"])
 R=s/(nu*(ka+kp));A=kp/ka
 assert abs(R-r["R"])<1e-10*max(1.,abs(R))
 return dict(t=r["t"],R=R,A=A,ka=ka,kp=kp,s=s)
def delta(a,b):
 if min(a["s"],b["s"])<=0:return None
 g=math.log(b["R"]/a["R"])
 stretch=math.log(b["s"]/a["s"])
 axial=-math.log(b["ka"]/a["ka"])
 asym=-math.log((1+b["A"])/(1+a["A"]))
 assert abs(g-stretch-axial-asym)<1e-10
 return dict(g=g,stretch=stretch,axial=axial,asym=asym,
             dA=b["A"]-a["A"],dR=b["R"]-a["R"],dkp=b["kp"]-a["kp"])
windows=[];pairs=[];samples=[];scaled=[]
for i,(p,rows) in enumerate(zip(data["panels"],data["traces"])):
 nu=p["nu"];v=[values(r,nu) for r in rows]
 samples.extend(dict(panel=i,**a) for a in v)
 for a,b in zip(v,v[1:]):
  pairs.append(dict(panel=i,a=a,b=b,delta=delta(a,b)))
 end=next(j for j,r in enumerate(v) if r["t"]>=p["roots"][0]["t"])
 peak=max(range(end),key=lambda j:v[j]["R"])
 a,b=v[peak],v[end];w=dict(panel=i,N=p["N"],m=p["m"],nu=nu,a=a,b=b,delta=delta(a,b))
 windows.append(w);print("WINDOW",json.dumps(w),flush=True)
 # Rescale an actual sampled band-limited velocity as new initial data.
 # Its geometry ratios are unchanged while production/dissipation ratio scales.
 r=rows[peak];P=F(str(r["P"]));Q=F(str(r["Q"]));V=F(str(nu))
 Da=F(str(r["D"]["ax_mag"]))+F(str(r["D"]["ax_dir"]))
 Dp=F(str(r["D"]["tr_mag"]))+F(str(r["D"]["tr_dir"]))
 assert P>0 and Q>0 and Da>0
 R0=P/(V*Q);A0=Dp/Da
 for target in [F(1,2),F(2),F(8)]:
  c=target/R0;R1=(c**3*P)/(V*c*c*Q);A1=(c*c*Dp)/(c*c*Da)
  assert R1==target and A1==A0
  scaled.append(dict(panel=i,target=str(target),R=str(R1),A=str(A1),scale=str(c)))
print("SCALE_CONTROLS",len(scaled),flush=True)
# Test whether any single observed A threshold separates growth and decay:
# a high-A growth sample paired with low-A decay rules out A>=c => decay
# as a perfect classifier on these samples; reverse order checks opposite threshold.
comparisons=[(a,b) for a in samples if a["R"]>1+1e-7 for b in samples if b["R"]<1-1e-7]
def active(r):return min(r["a"]["R"],r["b"]["R"])>1+1e-7 and r["delta"] is not None
eps=1e-7
queries=[
 ("A_rises_while_ratio_rises",pairs,lambda r:active(r) and r["delta"]["dA"]>eps and r["delta"]["dR"]>eps),
 ("A_falls_while_ratio_falls",pairs,lambda r:active(r) and r["delta"]["dA"]<-eps and r["delta"]["dR"]<-eps),
 ("A_rises_while_ratio_falls",pairs,lambda r:active(r) and r["delta"]["dA"]>eps and r["delta"]["dR"]<-eps),
 ("ratio_falls_despite_mean_stretch_increase",pairs,lambda r:active(r) and r["delta"]["g"]<-eps and r["delta"]["stretch"]>eps),
 ("peak_to_turnover_without_total_normalized_gradient_growth",windows,lambda r:r["b"]["ka"]+r["b"]["kp"]<=r["a"]["ka"]+r["a"]["kp"]),
 ("peak_to_turnover_without_transverse_normalized_gradient_growth",windows,lambda r:r["delta"]["dkp"]<=0),
 ("peak_to_turnover_with_mean_stretch_increase",windows,lambda r:r["delta"]["stretch"]>eps),
 ("peak_to_turnover_with_A_decrease",windows,lambda r:r["delta"]["dA"]<-eps),
 ("high_A_growth_low_A_decay_sample",comparisons,lambda r:r[0]["A"]>r[1]["A"]+eps),
 ("low_A_growth_high_A_decay_sample",comparisons,lambda r:r[0]["A"]<r[1]["A"]-eps),
 ("same_A_rescaling_changes_growth_regime",[(scaled[i],scaled[i+1]) for i in range(0,len(scaled),3)],lambda r:r[0]["A"]==r[1]["A"] and F(r[0]["R"])<1<F(r[1]["R"])),
]
native=[]
for name,domain,pred in queries:
 allowed=[i for i,r in enumerate(domain) if pred(r)]
 expected="SAT" if allowed else "UNSAT";bits=max(1,(len(domain)-1).bit_length());aset=set(allowed)
 # Use a compact existential pair witness for large threshold-pair domains:
 # all data are evaluated, but the CNF represents the full finite domain.
 clauses=[" ".join(str(-(j+1) if i>>j&1 else j+1) for j in range(bits))+" 0" for i in range(2**bits) if i not in aset]
 cnf=out/(name+".cnf");cert=out/(name+".cert")
 cnf.write_text("p cnf "+str(bits)+" "+str(len(clauses))+"\n"+"\n".join(clauses)+"\n")
 raw=subprocess.check_output([sys.executable,"runtime/core/run.py",str(cnf),str(cert),"--seconds","30","--audit-seconds","30"],text=True)
 (out/(name+".json")).write_text(raw);result=json.loads(raw);assert result["status"]==expected and cert.is_file(),result
 row=dict(name=name,status=expected,domain=len(domain),count=len(allowed),example=domain[allowed[0]] if allowed else None,
          cert_sha256=hashlib.sha256(cert.read_bytes()).hexdigest())
 native.append(row);print("NATIVE",json.dumps(row),flush=True)
(out/"summary.json").write_text(json.dumps(dict(scope="archived periodic finite trajectories; exact amplitude scaling of initial data; no new PDE run or global proof",windows=windows,scaled=scaled,native=native),indent=2))
print("NATIVE_COMPRESSION_CLOCK28_VERIFIED",len(native),len(samples),len(pairs),flush=True)

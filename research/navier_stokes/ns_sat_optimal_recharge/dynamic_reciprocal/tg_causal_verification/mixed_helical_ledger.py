"""Audit signed mixed-helicity cross-channel identities from saved field ledgers only."""
import csv,json,math,sys
from pathlib import Path
src,out=map(Path,sys.argv[1:]);out.mkdir(parents=True,exist_ok=True)
rows=[]
for p in src.rglob("*.json"):
 d=json.loads(p.read_text())
 if not isinstance(d,dict) or not all(k in d for k in ("channel_global","sha256","tag","Z","t","lane")):continue
 assert len(d["sha256"])==64
 h=d["channel_global"]
 def g(k):return h["helicity_"+k]
 zeros=[g(k)for k in ("p_pp","p_mp","m_pm","m_mm")]
 pairs=[g("p_pm")+g("m_pp"),g("p_mm")+g("m_mp")]
 T=(g("p_pm")+g("p_mm"))/2
 Tminus=-(g("m_pp")+g("m_mp"))/2
 scale=2*math.sqrt(d["Z"]*d["direct_b"]["projected_full_quadratic_norm2"])
 scale=max(scale,sum(abs(g(q))for q in ("p_pp","p_pm","p_mp","p_mm","m_pp","m_pm","m_mp","m_mm")),1e-300)
 worst=max(abs(x)for x in zeros+pairs+[2*(T-Tminus)])/scale
 assert worst<2e-10,(p,worst,zeros,pairs)
 a=dict(tag=d["tag"],lane=d["lane"],t=d["t"],sha256=d["sha256"],Z=d["Z"],H=d["H"],T=T,Tminus=Tminus,plus_advector=g("p_pm")/2,minus_advector=g("p_mm")/2,zero_max=max(map(abs,zeros)),pair_max=max(map(abs,pairs)),reference_scale=scale,relative_defect=worst)
 print("MIXED_HELICITY",json.dumps(a),flush=True);rows.append(a)
assert len(rows)>=21, len(rows)
assert len({r["tag"]for r in rows})==len(rows)
rows.sort(key=lambda r:(r["lane"],r["t"]))
(out/"summary.json").write_text(json.dumps(rows,indent=2))
with (out/"summary.csv").open("w")as f:
 w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
print("COMPLETE",len(rows),max(r["relative_defect"]for r in rows))

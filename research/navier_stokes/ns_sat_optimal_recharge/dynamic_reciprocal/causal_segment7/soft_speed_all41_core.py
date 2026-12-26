import csv, json, pathlib, subprocess, sys, argparse, hashlib
from fractions import Fraction as F
import itertools as it
from soft_speed_excess_core_panel import metrics, radial
def bounds(a,b):
 return (min(3*a,F(22,7)*a)+b,max(3*a,F(22,7)*a)+b)
def decompose(idx,r):
 R,S,nu,W=map(F,(r['R'],r['S'],r['nu'],r['W']))
 pu,pv,dr,ds=map(F,(r['pU'],r['pV'],r['du'],r['dv']))
 ex={k:F(v) for k,v in r['ex'].items()}
 g=S-R;K=F(13,4);assert g>0 and dr<0 and ds<0
 er,erp,_=radial(R,W,'ex');es,esp,_=radial(S,W,'ex')
 hr,hs=R*er,S*es;Hrp=er+R*erp;Hsp=es+S*esp
 C=(hs-hr)/g;Cr=(C-Hrp)/g;Cs=(Hsp-C)/g
 assert C>0 and Cr>0 and Cs>0
 dp,sp=-pu,-pv;dv,sv=nu*(4-2*R),nu*(4-2*S)
 assert dp+dv==dr and sp+sv==ds
 GP=sp-dp;GV=sv-dv;GD=ds-dr;assert GP+GV==GD and GV==-2*nu*g
 CP=Cr*dp+Cs*sp;CV=Cr*dv+Cs*sv;CD=Cr*dr+Cs*ds;assert CP+CV==CD<0
 J=K*g*g*C;X=K*g*g;assert J==ex['stock']
 KP=2*K*g*GP;KV=2*K*g*GV;Kgeo=6*K*g**3
 KPco=X*CP;KVco=X*CV
 assert C*KP+KPco==ex['P'] and C*KV+KVco==ex['Vforce'] and C*Kgeo==ex['Cpi']
 assert C*(KP+KV)+X*CD==ex['A']==K*ex['dstock']
 assert KV==-4*nu*X and CV<0 and ex['Vforce'] < -4*nu*J
 DL,DH=bounds(C*(KP+KV)+X*CD,C*Kgeo)
 XL,XH=bounds(KP+KV,Kgeo)
 assert (DL,DH)==(ex['Dlo'],ex['Dhi']) and 0<DL and XL>0
 # exact efficiency fraction at the two pi bounds; fractional-linear so extremes at endpoints
 eta=lambda pi:(pi*ex['A']+ex['Cpi'])/(C*(pi*(KP+KV)+Kgeo))
 elo,ehi=sorted([eta(F(3)),eta(F(22,7))]);assert 0<elo<=ehi<1
 cls='widen_J_grows' if GD>0 and ex['A']>0 else ('widen_J_declines' if GD>0 else ('shrink_J_declines' if GD<0 else 'stationary_gap'))
 if GD<=0:assert ex['A']<0
 return dict(id=idx,abc=r['abc'],nu=str(nu),W=str(W),R=str(R),S=str(S),q=str(-g),pU=str(pu),pV=str(pv),dr=str(dr),ds=str(ds),Zd_norm=r['Zd_norm'],class_=cls,
  g=str(g),gP=str(GP),gV=str(GV),gdot=str(GD),C=str(C),Cr=str(Cr),Cs=str(Cs),CdP=str(CP),CdV=str(CV),Cdot=str(CD),S_ex_scaled=str(J),X_kin_scaled=str(X),
  Xp_scaled=str(KP),Xv_scaled=str(KV),Xp_geo_pi=str(Kgeo),Pkin_to_ex=str(C*KP),Vkin_to_ex=str(C*KV),Pcoefficient=str(KPco),Vcoefficient=str(KVco),DEx_non_geometry=str(ex['A']),Ex_geo_pi=str(ex['Cpi']),
  actual_P_scaled=str(ex['P']),actual_Vforce_scaled=str(ex['Vforce']),raw_V_ibp_scaled=str(ex['V']),mixed_Vrem_scaled=str(ex['Vrem']),rawlo=str(ex['rawlo']),rawhi=str(ex['rawhi']),masterlo=str(ex['masterlo']),masterhi=str(ex['masterhi']),
  DL=str(DL),DH=str(DH),DXL=str(XL),DXH=str(XH),eta_lo=str(elo),eta_hi=str(ehi))
def summary(rows):
 from collections import Counter
 c=Counter(r['class_'] for r in rows)
 def count(pred):return sum(pred(r) for r in rows)
 def f(r,k):return F(r[k])
 keys={
 'positive_local_pressure':lambda r:f(r,'actual_P_scaled')>0,
 'negative_local_pressure':lambda r:f(r,'actual_P_scaled')<0,
 'pressure_speed_coefficient_positive':lambda r:f(r,'CdP')>0,
 'pressure_speed_coefficient_negative':lambda r:f(r,'CdP')<0,
 'pressure_gap_drive_positive':lambda r:f(r,'gP')>0,
 'pressure_gap_drive_negative':lambda r:f(r,'gP')<0,
 'direct_visc_force_negative':lambda r:f(r,'actual_Vforce_scaled')<0,
 'raw_visc_ibp_negative':lambda r:f(r,'raw_V_ibp_scaled')<0,
 'mixed_visc_remainder_positive':lambda r:f(r,'mixed_Vrem_scaled')>0,
 'mixed_visc_remainder_negative':lambda r:f(r,'mixed_Vrem_scaled')<0,
 'positive_raw_joint':lambda r:f(r,'rawlo')>0,
 'negative_raw_joint':lambda r:f(r,'rawhi')<0,
 'positive_master_prealloc_joint':lambda r:f(r,'masterlo')>0,
 'negative_master_prealloc_joint':lambda r:f(r,'masterhi')<0,
 'exact_C_decreases':lambda r:f(r,'Cdot')<0,
 'exact_weighted_kinetic_growth':lambda r:f(r,'DXL')>0
 }
 out={'N':len(rows),'class_counts':dict(c),'total':{k:count(p) for k,p in keys.items()},'by_class':{s:{k:count(lambda r:r['class_']==s and p(r)) for k,p in keys.items()} for s in c},'bounds':{}}
 for k in ['C','Cdot','gdot','eta_lo','eta_hi','actual_P_scaled','actual_Vforce_scaled','mixed_Vrem_scaled','DXL','DL']:
  a=min(rows,key=lambda r:f(r,k));b=max(rows,key=lambda r:f(r,k))
  out['bounds'][k]={'lo':a[k],'lo_id':a['id'],'hi':b[k],'hi_id':b['id'],'lo_float':float(f(a,k)),'hi_float':float(f(b,k))}
 return out
def main():
 a=argparse.ArgumentParser();a.add_argument('--out');x=a.parse_args()
 full=[metrics(abc,nu,W) for abc in it.product(range(-1,2),repeat=4) for nu in (F(1,10),F(1)) for W in map(F,(1,2,4,8))]
 rows=[decompose(idx,r) for idx,r in enumerate(full) if r['rank3'] and r['compression'] and r['both_above_cap'] and r['both_speeds_decline'] and r['ex_material_grows']]
 assert len(rows)==41
 summ=summary(rows);print('ALL41_SUMMARY',json.dumps(summ),flush=True)
 f=lambda r,k:F(r[k])
 queries={
 'weighted_growth_without_weighted_kinetic_growth':lambda r:f(r,'DXL')<=0,
 'speed_chord_nondeclining':lambda r:f(r,'Cdot')>=0,
 'material_source_exceeds_kinetic_bound':lambda r:f(r,'eta_hi')>1,
 'gap_widen_despite_insufficient_pressure':lambda r:f(r,'gdot')>0 and f(r,'gP')<=-f(r,'gV'),
 'nonnegative_direct_endpoint_visc_force':lambda r:f(r,'actual_Vforce_scaled')>=0,
 'kinetic_gap_shrinks_material_excess_grows':lambda r:r['class_']=='shrink_J_declines',
 'gap_widens_but_unweighted_excess_shrinks':lambda r:r['class_']=='widen_J_declines',
 'positive_mixed_residual_direct_visc_negative':lambda r:f(r,'mixed_Vrem_scaled')>0 and f(r,'actual_Vforce_scaled')<0,
 'pressure_and_visc_force_negative_geometry_grows':lambda r:f(r,'actual_P_scaled')<0 and f(r,'actual_Vforce_scaled')<0 and f(r,'DL')>0,
 }
 for name,p in queries.items():
  g=[r for r in rows if p(r)]
  print('QUERY',json.dumps({'query':name,'qualifying':len(g),'first':g[0] if g else None}),flush=True)
 if not x.out:return
 out=pathlib.Path(x.out);out.mkdir(parents=True,exist_ok=True)
 (out/'all41.json').write_text(json.dumps(rows,indent=2));(out/'summary.json').write_text(json.dumps(summ,indent=2))
 with (out/'all41.csv').open('w',newline='') as h:
  w=csv.DictWriter(h,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
 CORE=pathlib.Path('runtime/core/run.py');assert CORE.is_file();n=len(rows)
 domain=[tuple(range(1,n+1))]+[(-i,-j) for i in range(1,n+1) for j in range(i+1,n+1)]
 for name,p in queries.items():
  good=[i+1 for i,r in enumerate(rows) if p(r)];clauses=domain+[(-i,) for i in range(1,n+1) if i not in good]
  for i in range(1,n+1):assert all(any(v==i if v>0 else -v!=i for v in c) for c in clauses)==(i in good)
  cnf=out/(name+'.cnf');cert=out/(name+'.cert')
  cnf.write_text(f'p cnf {n} {len(clauses)}\n'+''.join(' '.join(map(str,c))+' 0\n' for c in clauses))
  result=subprocess.run([sys.executable,str(CORE),str(cnf),str(cert),'--seconds','10','--audit-seconds','20','--mode','default'],text=True,capture_output=True,timeout=40)
  (out/(name+'.core.json')).write_text(result.stdout);(out/(name+'.stderr')).write_text(result.stderr)
  ans=json.loads(result.stdout);assert result.returncode==0 and ans['status']==('SAT' if good else 'UNSAT'),(name,result.stdout,result.stderr)
  info={'query':name,'qualifying':len(good),'status':ans['status'],'native':ans,'cnf_sha256':hashlib.sha256(cnf.read_bytes()).hexdigest(),'certificate_sha256':hashlib.sha256(cert.read_bytes()).hexdigest()}
  if good:
   ss=cert.read_text().split();assert ss[0]=='v';vals={int(s) for s in ss[1:] if int(s)}
   assert all((i in vals)!=(-i in vals) for i in range(1,n+1));assert all(any(v in vals for v in c) for c in clauses)
   chosen=[i for i in vals if i>0];assert len(chosen)==1 and chosen[0] in good
   r=rows[chosen[0]-1];w=decompose(r['id'],metrics(tuple(r['abc']),F(r['nu']),F(r['W'])));assert w==r and p(w)
   (out/(name+'.witness.json')).write_text(json.dumps(w,indent=2));info['witness']=w
  print('CORE_RESULT',json.dumps(info),flush=True)
if __name__=='__main__':main()

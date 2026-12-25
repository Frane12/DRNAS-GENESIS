import csv,json,pathlib,subprocess,sys,argparse,hashlib,itertools as it
from fractions import Fraction as F
def row(N,B,cap_mode):
 # scalar/kine necessary-clock relaxation only, common T=1, nested compression unfinished at T_N
 BN=F(2)**N; eps=F(3,16)/BN**2;Tn=1-eps
 rows=[]
 Z=Eact=X=Gkin=Kforce=S=Gcrit=charge=expS=Ccreate=Cduration=Ca=CA2=0
 for n in range(1,N+1):
  b=F(2)**n;R=1/b;V=b**-3;mu=V*R**3
  delta=F(1,4)/b**2;sigma=F(3,8)/b**2;tau=delta+sigma
  stop_R=R/2+b*eps;rr=F(7,8)*R
  assert 0<eps<sigma and R/2<stop_R<=F(11,16)*R and stop_R<rr
  w=F(1) if cap_mode==1 else 1/F(n+1)**2;W=w*b
  r,s=(B-1)*b,B*b
  h=lambda t:t**3/(t+W)
  J=(h(s)-h(r))*b
  assert B>=3 and r>W
  # exact ramp q=−b t/delta, rho=R−bt²/(2delta), translation=Bb t/delta
  # g²=8b²(1−rho/R), so ∫ mu g² d(rho^-3) is a rational primitive.
  a=F(7,8);geom_ramp=F(24)/b*(F(1,6)+1/(3*a**3)-1/(2*a**2))
  geom_plateau=mu*b*b*(stop_R**-3-rr**-3)
  kin_endpoint=mu*b*b*stop_R**-3
  kin_ramp_end=mu*b*b*rr**-3
  force_ramp=kin_ramp_end-geom_ramp
  assert geom_ramp>=0 and geom_plateau>0 and force_ramp>=0
  assert kin_endpoint==geom_ramp+geom_plateau+force_ramp
  crit_endpoint=mu*J*stop_R**-3
  crit_geom_plateau=mu*J*(stop_R**-3-rr**-3)
  # upper bounds only; hypothetical completed clock charged for *every* unfinished cohort
  crossing_charge=R**-3*mu/tau
  # physical volume / exposure and weighted acceleration ceilings, Q>=b/2 during active interval
  E_i=V*(B*b)**2/2;Z_i=b*(tau-eps)
  exposure_i=8*J/b**3*tau # upper bound ∫ critical stock; positive monotonic ramp, rho>=R/2
  creation_i=V*(B*b)**2; duration_i=V/delta
  a_clock_i=4*((B-1)**2+B**2)*V/delta
  A2_clock_i=4*V*b**4*tau
  Z+=Z_i;Eact+=E_i;X+=kin_endpoint;Gkin+=geom_plateau+geom_ramp;Kforce+=force_ramp;S+=crit_endpoint;Gcrit+=crit_geom_plateau;charge+=crossing_charge;expS+=exposure_i;Ccreate+=creation_i;Cduration+=duration_i;Ca+=a_clock_i;CA2+=A2_clock_i
  rows.append(dict(n=n,b=str(b),R=str(R),V=str(V),mu=str(mu),tau=str(tau),delta=str(delta),rho_stop=str(stop_R),W=str(W),speed_U=str(r),speed_V=str(s),J=str(J),kin_endpoint=str(kin_endpoint),kin_geom=str(geom_plateau+geom_ramp),kin_recharge=str(force_ramp),crit_endpoint=str(crit_endpoint),crit_geom_plateau=str(crit_geom_plateau),hypothetical_crossing_charge=str(crossing_charge)))
 # scalar E′ law can be satisfied by a nonnegative donor stock, not an actual NS construction.
 E0=F(100);donor=E0-Z-Eact
 assert donor>0 and X==Gkin+Kforce and X<8 and Gkin<8 and charge<F(8,5) and Z<F(5,8)
 # H_e(s)−H_e(r) coefficient >= its W=b version; strict lower critical endpoint each cohort radius<=11R/16.
 jmin=F(B**3,B+1)-F((B-1)**3,B)
 Slo=F(16,11)**3*jmin*N
 Gclo=(F(16,11)**3-F(8,7)**3)*jmin*N
 assert S>=Slo>0 and Gcrit>=Gclo>0
 # finite occupancy clock, V^(1/3)=1/b
 occ=sum(F(5,8)/(F(2)**n)*B**2 for n in range(1,N+1))
 return dict(N=N,B=B,cap_mode=cap_mode,Tn=str(Tn),completed_crossings=0,E0=str(E0),Z_integral=str(Z),E_active=str(Eact),E_donor=str(donor),kin_endpoint=str(X),kin_geom=str(Gkin),kin_recharge=str(Kforce),crit_endpoint=str(S),crit_endpoint_lower=str(Slo),crit_geom_plateau_lower=str(Gcrit),crit_geom_uniform_per_n=str(Gclo),charged_even_if_complete=str(charge),crit_exposure_bound=str(expS),creation_bound=str(Ccreate),cross_duration_bound=str(Cduration),normalized_acceleration_bound=str(Ca),weighted_A2_proxy_bound=str(CA2),occupancy_bound=str(occ),cohorts=rows)
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--out');x=ap.parse_args();out=pathlib.Path(x.out) if x.out else None
 rows=[row(N,B,c) for N,B,c in it.product(range(1,17),(3,4,5),(1,2))]
 f=lambda r,k:F(r[k])
 qs={
 'kinetic_telescoping_violation':lambda r:f(r,'kin_endpoint')!=f(r,'kin_geom')+f(r,'kin_recharge'),
 'kinetic_or_crossing_bound_violation':lambda r:f(r,'kin_endpoint')>=8 or f(r,'kin_geom')>=8 or f(r,'charged_even_if_complete')>=F(8,5),
 'critical_lower_linearity_violation':lambda r:f(r,'crit_endpoint')<f(r,'crit_endpoint_lower'),
 'incomplete_zero_crossings_positive_critical_endpoint':lambda r:r['completed_crossings']==0 and f(r,'crit_endpoint')>0,
 'finite_budgets_critical_endpoint_exceeds_100':lambda r:r['completed_crossings']==0 and f(r,'kin_endpoint')<8 and f(r,'kin_geom')<8 and f(r,'charged_even_if_complete')<F(8,5) and f(r,'E_donor')>0 and f(r,'crit_endpoint')>100,
 'finite_budgets_critical_geometric_plateau_exceeds_100':lambda r:f(r,'kin_geom')<8 and f(r,'charged_even_if_complete')<F(8,5) and f(r,'crit_geom_plateau_lower')>100,
 'finite_budgets_critical_to_kinetic_ratio_exceeds_20':lambda r:f(r,'crit_endpoint')>20*f(r,'kin_endpoint'),
 }
 for name,p in qs.items():
  g=[r for r in rows if p(r)];first={k:v for k,v in g[0].items() if k!='cohorts'} if g else None
  print('PANEL',json.dumps({'query':name,'qualifying':len(g),'total':len(rows),'first':first}),flush=True)
 if not out:return
 out.mkdir(parents=True,exist_ok=True)
 (out/'rational_catalog.json').write_text(json.dumps(rows,indent=2))
 with (out/'prefix_summary.csv').open('w',newline='') as h:
  fields=[k for k in rows[0] if k!='cohorts'];w=csv.DictWriter(h,fieldnames=fields,extrasaction='ignore');w.writeheader();w.writerows(rows)
 CORE=pathlib.Path('runtime/core/run.py');assert CORE.is_file();n=len(rows)
 domain=[tuple(range(1,n+1))]+[(-i,-j) for i in range(1,n+1) for j in range(i+1,n+1)]
 for name,p in qs.items():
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
   r=rows[chosen[0]-1];w=row(r['N'],r['B'],r['cap_mode']);assert w==r and p(w)
   (out/(name+'.witness.json')).write_text(json.dumps(w,indent=2));info['witness']={k:v for k,v in w.items() if k!='cohorts'}
  print('CORE_RESULT',json.dumps(info),flush=True)
if __name__=='__main__':main()

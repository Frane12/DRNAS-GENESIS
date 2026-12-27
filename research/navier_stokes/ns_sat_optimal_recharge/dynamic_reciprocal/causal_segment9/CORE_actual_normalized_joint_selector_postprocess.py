#!/usr/bin/env python3
"""Actual same-history normalized joint selector of b1432cfc, raw geometry inputs.
Q_sp/Q_Ksp recovered algebraically from measured full signed tangent (not
a second independently reconstructed spatial contraction). No reset at mask changes."""
import json,sys,math
from pathlib import Path
import numpy as np
raw=json.load(open(sys.argv[1]));native=json.load(open(sys.argv[2]));out=sys.argv[3]
nu=raw['nu'];assert nu==native['nu'] and raw['field_sha']==native['field_sha']
# Euler explicitly not normalized by viscosity.
if nu==0:
 d=dict(scope='Euler: normalized J selector not defined, use raw p+x law only',nu=0.,raw_integrals=raw['integrals'])
 json.dump(d,open(out,'w'));print('NORMALIZED_J_EULER_NOT_APPLICABLE',json.dumps(d),flush=True);sys.exit()
kap=.2;dense=native['dense'];native_record={};M=0.
for d in dense:
 P=d['U']*d['Z'];M=max(M,P);native_record[round(d['t'],12)]=(P,M)
rows=[]
for x in raw['rows']:
 U,Z,A,P=[x[k] for k in ('U','Z','A','P')];Up,Zp,Ap,Pp=[x[k] for k in ('Uprime','Zprime','A_prime','Pprime')]
 c=Z/U;m=A/Z;p=P/Z;k=p-nu*m;sp=2*nu*c;cp=c*(Zp/Z-Up/U);chi=k/(nu*c);kp=(Pp-nu*Ap)/Z-k*Zp/Z;chis=(kp-k*cp/c)/(nu*c*sp)
 lam=x['B']/x['Be'];De=(x['Db']+x['I']/2)/(c*x['Be']);Kc=m/c;pi=p/(nu*c);Y=x['x']/(nu*c);z=x['z_e']/(2*nu*nu*c*c);p_hat=x['p0']/(2*nu*nu*c*c)
 assert abs(pi-chi-Kc)<=2e-8*max(1.,abs(pi))
 Kcs=Kc*(Up/U+Ap/A-2*Zp/Z)/sp;Ys=(x['xprime']-x['x']*cp/c)/(nu*c*sp);zs=(x['z_eprime']-2*x['z_e']*cp/c)/(2*nu*nu*c*c*sp)
 He=max(z,0)+Y*Y/2;Hs=(zs if z>0 else 0)+Y*Ys
 xi=max(0.,1-1/chi) if chi>1 else 0.;xis=chis/(chi*chi) if chi>1 else 0.
 ae=1+chi+Y-2*De;bz=2+3*chi-2*De
 P0=.5*(pi+Y)**2+.5*Y*Y+(1+chi)*(pi+Y)-chi-2*(Kc+De)*Y+(lam-1)*pi*Kc-(chi-Kc)*De
 P1=(ae-Kc+chi)*Y*Y+(lam*pi*Kc-(chi-Kc)*De)*Y
 Pjoint=P0+kap*P1
 P0min=.5*chi**2+3*chi*Kc+.25*Kc*Kc+1.5*Kc-chi-.25+(1+chi)*De-De*De+(lam-1)*pi*Kc
 pcpos=kap*bz-1;pcneg=1+kap*Y
 masks=dict(active=chi>1,De_range=(0<=De<=min(1+chi,1.5*(chi-1))),Y_nonnegative=Y>=0,ae_range=ae>=Kc-chi,lambda_bound=lam*pi*Kc>=(chi-Kc)*De)
 fav=all(masks.values())
 if fav:
  assert Pjoint>=.5*chi*chi+.25*Kc*Kc-1e-8*max(1.,abs(Pjoint)) and pcpos>=-1e-10 and pcneg>=0,(masks,Pjoint,pcpos,pcneg)
 Qphys=(x['Rgeom']+x['geom_viscous'])/(2*nu*nu*c*c)
 Qsp=Qphys-(2*Kc*Y+(1-lam)*pi*Kc+(2*chi-pi)*De+2*De*Y)
 lamRX=(x['Kprime']-x['pw'])/(2*nu*nu*c*c*x['Be'])
 QKsp=lamRX-((Kc-chi)*Y-lam*pi*Kc+(chi-Kc)*De)
 Je=x['J_e']/(4*nu**3*c**3)
 end=Kc+Y+kap*He+1/(2*kap);assert end>=-1e-8*max(1.,abs(end))
 Is=xi*(chis+chi);Ss=xis*end+xi*(Kcs+Ys+kap*Hs);net=Is+Ss
 signed_pressure_pos=xi*pcpos*max(z,0);signed_pressure_neg=xi*pcneg*max(-z,0);alg=xi*Pjoint;reaction=signed_pressure_pos+signed_pressure_neg+alg
 rhs_parts=dict(spatial=xi*Qsp,pressure_jerk=xi*kap*Je*(z>0),mixed=xi*kap*Y*(QKsp-p_hat),activation=xis*end)
 rhs=sum(rhs_parts.values());err=net+reaction-rhs;rel=abs(err)/max(1.,abs(net),abs(reaction),abs(rhs));assert rel<1e-6,(x['t'],err,rel)
 product,M=native_record[round(x['t'],12)];record_sampled=product>=M-1e-12*max(1.,M) and chi>1
 ld=max(0.,Up/U+Zp/Z) if record_sampled else 0.
 row=dict(t=x['t'],chi=chi,Kc=Kc,pi=pi,Y=Y,De=De,lambda_=lam,ae=ae,bz=bz,P0=P0,P1=P1,Pjoint=Pjoint,P0min=P0min,pcpos=pcpos,pcneg=pcneg,pressure_positive=signed_pressure_pos,pressure_negative=signed_pressure_neg,algebra=alg,reaction=reaction,rhs=rhs,rhs_parts=rhs_parts,net=net,Is=Is,Ss=Ss,Sjoint=xi*end,z=z,p_hat=p_hat,Qsp=Qsp,QKsp=QKsp,Je=Je,xi=xi,xis=xis,sprime=sp,favorable=fav,masks=masks,adverse_active=(chi>1 and not fav),negative_Pjoint=Pjoint<0,negative_pressure_reaction=(signed_pressure_pos+signed_pressure_neg<0),record_sampled=record_sampled,record_Ldot_sampled=ld,favorable_record_lower=.5*chi*ld if fav else 0.,err=err,error_relative=rel)
 rows.append(row)
 print('NORMALIZED_J_ACTUAL_SAMPLE',raw['N'],row['t'],row['chi'],row['Y'],row['De'],row['Pjoint'],row['favorable'],row['record_sampled'],row['error_relative'],flush=True)
ts=np.array([r['t'] for r in rows]);dt=np.diff(ts);sp=np.array([r['sprime'] for r in rows]);integ={}
def summ(v):
 a=np.array(v,dtype=float);trap=lambda b:float(np.sum(dt*(b[:-1]+b[1:])/2))
 return dict(signed=trap(a),positive=trap(np.maximum(a,0.)),negative=trap(np.minimum(a,0.)))
for k in ('pressure_positive','pressure_negative','algebra','reaction','rhs','net','Is','Ss','err'):
 f=np.array([r[k] for r in rows])*sp;integ[k]=summ(f)
 for mask in ('favorable','adverse_active','record_sampled','negative_Pjoint','negative_pressure_reaction'):
  a=np.array([r[mask] for r in rows]);integ[k+'.'+mask]=summ(f*a)
for k in rows[0]['rhs_parts']:
 f=np.array([r['rhs_parts'][k] for r in rows])*sp;integ['rhs.'+k]=summ(f)
integ['record_Ldot_sampled']=summ([r['record_Ldot_sampled'] for r in rows]);integ['favorable_record_lower']=summ([r['favorable_record_lower'] for r in rows])
integ['S_endpoint_change']=rows[-1]['Sjoint']-rows[0]['Sjoint'];integ['S_trapezoid_error']=integ['S_endpoint_change']-integ['Ss']['signed']
dur={}
for k in ('favorable','adverse_active','record_sampled','negative_Pjoint','negative_pressure_reaction'):
 v=[r[k] for r in rows];dur[k]=dict(sample_count=sum(v),sampled_duration_trapezoid=summ(v)['signed'],transitions=[dict(bracket=[a['t'],b['t']],enter=b[k]) for a,b in zip(rows,rows[1:]) if a[k]!=b[k]])
report=dict(scope='Actual periodic numerical full field tangent plus original dense native sampled product record. Whole J signed before masks, no reset. All Qsp/QKsp recovered algebraically from actual raw tangent, not independent spatial-term verification. Sample sign brackets and masked trapezoids not continuum certification; no claimed universal coefficient closure.',nu=nu,N=raw['N'],T=raw['T'],field_sha=raw['field_sha'],rows=rows,integrals=integ,duration=dur)
json.dump(report,open(out,'w'),sort_keys=True)
print('NORMALIZED_J_ACTUAL_SUMMARY',json.dumps({k:v for k,v in report.items() if k!='rows'}),flush=True)

#!/usr/bin/env python3
"""Bounded restart of actual accepted TG checkpoint; no rerun from t0.
Uses the original pseudo_tg.Grid and RK4, strict cube 2/3 cut, actual stage guards.
Native diagnostics and full Fourier checkpoints only, expensive full continuum audit deferred.
"""
import argparse,csv,hashlib,json,math,os,sys,time
from pathlib import Path
import numpy as np
from pseudo_tg import Grid,pad_state,snapshot,atomic_json
GUARD_TAIL=1e-4;GUARD_CFL=.45;NU=.01
def sha(path):
 h=hashlib.sha256()
 with open(path,'rb')as f:
  for b in iter(lambda:f.read(1024**2),b''):h.update(b)
 return h.hexdigest()
def fieldmeta(path):
 m=json.loads(path.with_suffix('.json').read_text())
 assert sha(path)==m['sha256'] and path.stat().st_size==m['bytes'],f'bad checkpoint {path}'
 return m
def read_state(path):
 m=fieldmeta(path)
 with np.load(path,allow_pickle=False)as f:
  n=int(f['n']);K=int(f['cut']);t=float(f['t']);nu=float(f['nu'])
  assert n==m['n'] and K==m['K'] and abs(t-m['t'])<1e-12 and nu==NU and nu==m['nu']
  full=f['u']; assert full.shape==(3,n,n,n) and np.isfinite(full).all()
  U=full[...,:n//2+1].copy()
  neg=(-np.arange(n))%n
  for z in range(1,(n+1)//2):
   assert np.max(abs(full[...,n-z]-U[:,neg[:,None],neg[None,:],z].conj()))<1e-13
  for name in ('J','Jr','M'):
   assert abs(float(f[name])-m[name])<1e-12
  del full
 g=Grid(n);assert K==g.K
 assert np.max(abs(U*np.logical_not(g.mask)))<1e-13
 e,z,d,tz,td=g.stats(U,NU)
 for k,v in [('E',e),('Z',z),('D',d)]:
  assert abs(v-m[k])<1e-10*max(1,abs(v)),(k,v,m[k])
 assert td<=GUARD_TAIL*(1+1e-10),('unaccepted source tail',td)
 assert np.max(abs(g.kx*U[0]+g.ky*U[1]+g.kz*U[2]))<1e-10
 return g,U,m

def manifests(folder):
 return [(p,fieldmeta(p))for p in sorted(Path(folder).rglob('field_*.npz'))]
def select(args):
 base=manifests(args.base);half=manifests(args.half)
 assert base and half
 # Actual terminal summaries and gates must exist on both original jobs.
 s0=list(Path(args.base).rglob('summary.json'));s1=list(Path(args.half).rglob('summary.json'))
 assert len(s0)==len(s1)==1
 ss=[json.loads(p.read_text())for p in (s0[0],s1[0])]
 if args.from_n==96:
  assert all(s['n']==96 and s['reason']=='guard_stop'and s['final']['tailD']<=GUARD_TAIL and s['rejected_attempt']['tailD']>GUARD_TAIL for s in ss)
 else:
  assert all(s['n']==args.from_n and s['reason'] in ('guard_stop','complete','wall_budget_stop') for s in ss)
 if args.from_n!=96 and any(s['reason']=='wall_budget_stop'for s in ss):
  atomic_json(Path(args.out),dict(skip=True,reason='stage wall budget stopped before resolution gate; no unnecessary refinement',source_summaries=ss));return
 cap=min(s['T_accepted']for s in ss)
 if cap>=args.T-1e-12:
  atomic_json(Path(args.out),dict(skip=True,reason='both lanes reached requested target',source_summaries=ss));return
 # Require common actual half-second checkpoint no later than either endpoint.
 candidates=[]
 for p,m in base:
  if m['n']!=args.from_n or m['t']>=cap-1e-10 or abs(2*m['t']-round(2*m['t']))>1e-10:continue
  for q,k in half:
   if k['n']==args.from_n and abs(m['t']-k['t'])<1e-11:candidates.append((p,m,q,k))
 assert candidates,'no common actual accepted half-second earlier checkpoint'
 p,m,q,k=max(candidates,key=lambda x:x[1]['t'])
 if args.required_time is not None:assert abs(m['t']-args.required_time)<1e-11,(m['t'],args.required_time)
 g,u,m=read_state(p);h,v,k=read_state(q)
 assert g.n==h.n and g.K==h.K
 delta=u-v;rel=(g.norm2(delta)/max(g.norm2(u),1e-300))**.5
 hz=(g.ip(g.k2*delta,g.k2*delta)/max(g.ip(g.k2*u,g.k2*u),1e-300))**.5
 atomic_json(Path(args.out),dict(skip=False,base=str(p),half=str(q),t=m['t'],source_n=g.n,base_SHA256=m['sha256'],half_SHA256=k['sha256'],source_base=m,source_half=k,
   matched_field_L2_relative=rel,matched_field_H2_relative=hz,base_minus_half={key:m[key]-k[key]for key in ('E','Z','P','D','H','J','Jr','M')},source_summaries=ss))

def run(args):
 sel=json.loads(Path(args.selection).read_text());out=Path(args.out);out.mkdir(parents=True,exist_ok=True)
 if sel['skip']:atomic_json(out/'skip.json',sel);return
 path=Path(sel['base']);assert sha(path)==sel['base_SHA256']
 old,U0,source=read_state(path);g=Grid(args.n);assert args.n>old.n
 # Embed the old retained Fourier coefficients exactly; neither resample nor renormalize.
 U=pad_state(U0,old,g.n);del U0
 t0=float(source['t']);dt=args.dt;T=args.T
 assert abs(round((T-t0)/dt)*dt-(T-t0))<1e-11
 stride=round(.02/dt);savestep=round(.5/dt);assert abs(stride*dt-.02)<1e-11 and abs(savestep*dt-.5)<1e-11
 assert dt*NU*3*g.K*g.K<2.5
 Eanchor,Zanchor,Danchor,_,_=g.stats(U,NU)
 assert abs(Eanchor-source['E'])<1e-12 and abs(Zanchor-source['Z'])<1e-11
 J=float(source['J']);Jr=float(source['Jr']);M=float(source['M']);J0=J;Jr0=Jr
 Eprev=Eanchor;Zprev=Zanchor;energy_loss=0.;last=0;rows=[];saved=set();crossings=[];max_cfl=0.;reject=None;reason='complete';start=time.monotonic()
 total=round((T-t0)/dt);row=None;stage_guard_max=0.
 atomic_json(out/'anchor.json',dict(selection=sel,n=args.n,K=g.K,dt=dt,t0=t0,embedded_E=Eanchor,embedded_Z=Zanchor,embedded_D=Danchor,history_splice='same primary source t0; discard overlapping old suffix before combining; J,Jr,M carried from anchor exactly'))
 f=open(out/'trajectory.csv','w',newline='',buffering=1);cw=None
 def save(row,state):
  if row['step'] in saved:return
  snapshot(out/('field_%06d.npz'%row['step']),state,dict(row,n=args.n,K=g.K,nu=NU,dt=dt))
  saved.add(row['step'])
 def diagnostic(step,state,meta_J,meta_Jr,meta_M,loss):
  d=g.diagnostic(state,NU,dt);d.update(step=step,t=t0+step*dt,dt=dt,M=meta_M,J=meta_J,J_segment=meta_J-J0,Jr=meta_Jr,Jr_segment=meta_Jr-Jr0,max_CFL=max_cfl,energy_loss_segment=loss,energy_time_quadrature_residual=d['E']-Eanchor+loss)
  return d
 def log(step,why,deep=False):
  nonlocal row,cw
  d=diagnostic(step,U,J,Jr,M,energy_loss);d['reason']=why;row=d;rows.append(d)
  if cw is None:cw=csv.DictWriter(f,fieldnames=list(d));cw.writeheader()
  cw.writerow(d);f.flush()
  if deep:save(d,U)
  print(f"N={args.n} dt={dt} t={d['t']:.9g} H={d['H']:.9g} tailD={d['tailD']:.6g} J={J:.9g} {why}",flush=True)
  atomic_json(out/'progress.json',dict(n=args.n,dt=dt,t0=t0,T_accepted=d['t'],steps_accepted=step,final=d,crossings=crossings,status='running'))
 def check(state,cfl=None):
  nonlocal stage_guard_max
  e,z,d,tz,td=g.stats(state,NU);stage_guard_max=max(stage_guard_max,td)
  ok=np.isfinite([e,z,d,tz,td]).all() and td<=GUARD_TAIL and (cfl is None or cfl<=GUARD_CFL)
  return ok,dict(E=e,Z=z,D=d,tailZ=tz,tailD=td,CFL=cfl)
 log(0,'restart_anchor',True);prev_H=row['H']
 for step in range(1,total+1):
  if time.monotonic()-start>args.wall_minutes*60:
   reason='wall_budget_stop';break
  Jprev,Jrprev,Mprev,lossprev=J,Jr,M,energy_loss
  ok,r=check(U)
  if not ok:reason='guard_stop';reject=dict(stage=1,attempted_step=step,t=t0+step*dt,**r);break
  k1,c1=g.rhs(U,NU);cfl=dt*c1
  if cfl>GUARD_CFL:reason='guard_stop';reject=dict(stage=1,attempted_step=step,t=t0+step*dt,**dict(r,CFL=cfl));break
  y2=U+.5*dt*k1;ok,r=check(y2)
  if not ok:reason='guard_stop';reject=dict(stage=2,attempted_step=step,t=t0+step*dt,**r);break
  k2,c2=g.rhs(y2,NU);cfl=dt*max(c1,c2)
  if cfl>GUARD_CFL:reason='guard_stop';reject=dict(stage=2,attempted_step=step,t=t0+step*dt,**dict(r,CFL=cfl));break
  y3=U+.5*dt*k2;ok,r=check(y3)
  if not ok:reason='guard_stop';reject=dict(stage=3,attempted_step=step,t=t0+step*dt,**r);break
  k3,c3=g.rhs(y3,NU);cfl=dt*max(c1,c2,c3)
  if cfl>GUARD_CFL:reason='guard_stop';reject=dict(stage=3,attempted_step=step,t=t0+step*dt,**dict(r,CFL=cfl));break
  y4=U+dt*k3;ok,r=check(y4)
  if not ok:reason='guard_stop';reject=dict(stage=4,attempted_step=step,t=t0+step*dt,**r);break
  k4,c4=g.rhs(y4,NU);cfl=dt*max(c1,c2,c3,c4)
  cand=g.project(U+(dt/6)*(k1+2*k2+2*k3+k4))*g.mask
  ok,r=check(cand,cfl);e,z=r['E'],r['Z']
  if not ok or e>Eprev+1e-11*.125:
   reason='guard_stop';reject=dict(stage='endpoint',attempted_step=step,t=t0+step*dt,energy_increase=e-Eprev,**r);break
  fJ=[];hr=[]
  for yy,kk in zip((U,y2,y3,y4),(k1,k2,k3,k4)):
   zz=g.ip(yy,g.k2*yy);hh=g.ip(g.k2*yy,kk)
   fJ.append(max(hh,0.)**2/zz**3);hr.append(hh/(2*zz**2))
  J+=dt/6*(fJ[0]+2*fJ[1]+2*fJ[2]+fJ[3])
  if z>M:Jr+=max(0.,.5*(hr[0]+hr[3]))*math.log(z/M);M=z
  energy_loss+=.5*dt*NU*(Zprev+z);Eprev=e;Zprev=z;max_cfl=max(max_cfl,cfl)
  # Exact accepted endpoint H (using actual projected tangent), not a fitted derivative.
  # The extra RHS is also an independent sign check; subsequent step uses no stale RHS.
  kend,_=g.rhs(cand,NU);Hend=g.ip(g.k2*cand,kend)
  sign=(prev_H>0)!=(Hend>0)
  if sign:
   prevrow=diagnostic(step-1,U,Jprev,Jrprev,Mprev,lossprev);prevrow['reason']='crossing_left'
   save(prevrow,U)
   crossings.append(dict(t_left=t0+(step-1)*dt,t_right=t0+step*dt,H_left=prev_H,H_right=Hend))
  U=cand;last=step;prev_H=Hend
  del k1,k2,k3,k4,y2,y3,y4,kend
  if step%stride==0 or sign or step==total:
   deep=sign or step%savestep==0 or step==total
   log(step,'crossing_right'if sign else 'sample',deep)
 if row['step']!=last:log(last,reason,True)
 save(row,U);f.close()
 summary=dict(method='same accepted TG Fourier cube Galerkin RK4; restart, strict stage tail/CFL; full signed continuum audit deferred to checkpoint lane',
  n=g.n,K=g.K,nu=NU,dt=dt,t0=t0,T_requested=T,T_accepted=t0+last*dt,steps_accepted=last,
  reason=reason,rejected_attempt=reject,guard_tailD=GUARD_TAIL,guard_CFL=GUARD_CFL,max_CFL=max_cfl,
  stage_tail_max_including_rejected=stage_guard_max,initial_E=Eanchor,initial_Z=Zanchor,anchor_J=J0,anchor_Jr=Jr0,final=row,crossings=crossings,
  energy_time_quadrature_residual=row['E']-Eanchor+energy_loss,diagnostic_rows=len(rows),full_fields=len(saved))
 atomic_json(out/'summary.json',summary);print(json.dumps(summary,indent=2),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();sub=p.add_subparsers(dest='cmd',required=True)
 q=sub.add_parser('select');q.add_argument('--base',required=True);q.add_argument('--half',required=True);q.add_argument('--from-n',type=int,required=True);q.add_argument('--T',type=float,default=8);q.add_argument('--required-time',type=float);q.add_argument('--out',required=True)
 q=sub.add_parser('run');q.add_argument('--selection',required=True);q.add_argument('--n',type=int,required=True);q.add_argument('--dt',type=float,required=True);q.add_argument('--T',type=float,default=8);q.add_argument('--wall-minutes',type=float,default=240);q.add_argument('--out',required=True)
 a=p.parse_args();select(a)if a.cmd=='select'else run(a)

"""Checkpoint selection, signed readout augmentation and segment audit; never change RHS/RK."""
import argparse,csv,hashlib,json,math,os,shutil
from pathlib import Path
import numpy as np
EXPECTED='e1b7feaa3c54b18929023504ea2ecbeef4f3b36dfe40ea4c325136f246725dd0'
def sha(p):
 with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def rows(p):
 with open(p) as f:return list(csv.DictReader(f))
def checkpoint(path):
 with np.load(path,allow_pickle=False) as ck:
  d={k:ck[k] for k in ck.files}
  assert int(d['n'])==192 and int(d['m'])==1 and float(d['nu'])==.00265
  h=d['h'];assert h.shape==(3,192,192,97) and np.isfinite(h).all()
  n=192;k=np.fft.fftfreq(n)*n;kz=np.fft.rfftfreq(n)*n
  k2=k[:,None,None]**2+k[None,:,None]**2+kz[None,None,:]**2
  mask=(abs(k[:,None,None])<=63)&(abs(k[None,:,None])<=63)&(abs(kz[None,None,:])<=63)
  assert np.linalg.norm(h[:,~mask])<=2e-13*np.linalg.norm(h)
  div=k[:,None,None]*h[0]+k[None,:,None]*h[1]+kz[None,None,:]*h[2]
  assert np.linalg.norm(div)<=2e-11*np.linalg.norm(h)
  e=np.sum(abs(h)**2,axis=0)*np.where((kz==0)|(kz==96),1,2);z=k2*e;p=k2*z;hi=k2>(.8*63)**2
  info=dict(t=float(d['t']),M=float(d['M']),E=.5*float(e.sum())/n**6,Z=.5*float(z.sum())/n**6,D=.00265*float(p.sum())/n**6,tail_Z=float(z[hi].sum()/z.sum()),tail_D=float(p[hi].sum()/p.sum()))
  assert info['M']>=info['Z']*(1-2e-13)
  return d,info
def select(root):
 lane=root/'lane';run=json.loads((lane/'run.json').read_text())
 assert run['dt_factor']==.5 and run['max_dt']==.004 and run['stop_on_tail']
 rc=int((root/'solver.exit').read_text()); assert rc in (0,124)
 last=run['last']; assert last['eligible'] and run['termination']!='tail_gate'
 p=lane/'latest-step.npz';d,info=checkpoint(p)
 # A completed anchor may be newer than the every-20 native checkpoint.
 a=lane/'latest-anchor.npz'
 with np.load(a,allow_pickle=False) as ck:at=float(ck['t'])
 if at>info['t'] and abs(at-last['t'])<1e-12 and any(abs(float(r['t'])-at)<1e-12 for r in rows(lane/'signed.csv')):
  p=a;d,info=checkpoint(p)
  d.update(step=np.array(last['step']),factor=np.array(.5),max_dt=np.array(.004))
 assert float(d['factor'])==.5 and float(d['max_dt'])==.004
 assert info['tail_D']<=.05 and info['tail_Z']<=.01
 info.update(step=int(d['step']),source_sha256=sha(p),source_file=p.name)
 return d,info
def prepare(source,dest,segment,target):
 d,i=select(source)
 if segment==1:
  assert i['source_sha256']==EXPECTED and i['step']==4020 and abs(i['t']-1.658964409028586)<1e-14
 assert i['t']<target and target<=3.2
 np.savez(dest,**d)
 print(json.dumps(i,indent=2))
def patch(staged):
 p=staged/'geometric_gate.py';s=p.read_text()
 old="len(steps)==m['nsteps']";assert s.count(old)==1
 p.write_text(s.replace(old,"len(steps)==m['nsteps']-int(g[0]['step'])"))
 p=staged/'stream_b.py';s=p.read_text()
 changes=[
  ('B=np.zeros_like(w); Dpv=div=0.', 'B=np.zeros_like(w); Dpv=div=magomega=0.; omega2=dot(w,w); V4=avg(omega2**2)'),
  ('U=bg.inv(1j*k*wh);Dpv+=avg(dot(U,U));del U','U=bg.inv(1j*k*wh);Dpv+=avg(dot(U,U)); wd=dot(w,U);magomega+=avg(np.divide(wd*wd,omega2,out=np.zeros_like(wd),where=omega2>0));del U,wd'),
  ('bn=np.sqrt(dot(B,B));W=avg(bn**3);','bn=np.sqrt(dot(B,B));stretch2=avg(bn**2);W=avg(bn**3);'),
  ('pressure=0.','pressure=pressure_P=Hess2=0.'),
  ('pressure-=avg(wt[i]*w[j]*bg.inv(-ki*kj*ph))','hp=bg.inv(-ki*kj*ph);pressure-=avg(wt[i]*w[j]*hp);pressure_P-=avg(w[i]*w[j]*hp);Hess2+=avg(hp*hp);del hp'),
  ('del ph','del ph,omega2'),
  ('raw_pressure=3*pressure,','omega_fourth=V4,stretch2=stretch2,pressure_P=pressure_P,pressure_Hessian_rms=np.sqrt(Hess2),D_omega_mag=nu*magomega,D_omega_dir=D-nu*magomega,raw_pressure=3*pressure,')]
 for a,b in changes:
  assert s.count(a)==1,(a,s.count(a));s=s.replace(a,b)
 p.write_text(s)
def audit(root,target,segment):
 run=json.loads((root/'lane/run.json').read_text()); parent=json.loads((root/'parent.json').read_text());g=rows(root/'lane/global.csv');s=rows(root/'lane/signed.csv')
 assert abs(float(g[0]['t'])-parent['t'])<1e-12 and int(g[0]['step'])==parent['step']
 elig=lambda r:float(r['tail_D'])<=.05 and float(r['tail_Z'])<=.01
 assert all(elig(r) for r in g[:-1])
 cumulative=0.;prev=None;out=[]
 for r in g:
  if not elig(r):break
  t,z,P,D,H=map(float,(r['t'],r['Z'],r['P'],r['D'],r['H'])); rate=max(H,0)**2/z**3
  if prev:cumulative+=(t-prev[0])*(rate+prev[1])/2
  out.append(dict(t=t,Z=z,P=P,D=D,H=H,R=P/D,G=max(P,0)**4/(z*z*D**3),Jplus_rate=rate,Jplus_segment_sampled=cumulative));prev=t,rate
 with open(root/'G-Jplus.csv','w') as f:
  w=csv.DictWriter(f,fieldnames=out[0].keys());w.writeheader();w.writerows(out)
 for r in s:
  a=float(r['D_omega_mag']);b=float(r['D_omega_dir']);d=float(r['D'])
  assert a>=0 and b>=-1e-12 and abs(a+b-d)<1e-10
 result=dict(segment=segment,target=target,termination=run['termination'],solver_exit=int((root/'solver.exit').read_text()),first=parent,last_eligible=out[-1],next_checkpoint=None,continue_segment=False)
 if result['solver_exit'] in (0,124) and run['termination']!='tail_gate' and elig(g[-1]):
  try:
   _,info=select(root);result['next_checkpoint']=info
   # Only proceed with verified forward progress; cap planned four segments.
   result['continue_segment']=bool(info['t']>parent['t']+1e-9 and info['t']<3.2-1e-12 and segment<4)
  except AssertionError:result['checkpoint_rejected']=True
 (root/'segment-summary.json').write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps(result,indent=2))
 with open(os.environ['GITHUB_OUTPUT'],'a') as f:f.write('continue='+str(result['continue_segment']).lower()+'\n')
if __name__=='__main__':
 p=argparse.ArgumentParser();sub=p.add_subparsers(dest='op',required=True)
 q=sub.add_parser('patch');q.add_argument('staged',type=Path)
 q=sub.add_parser('prepare');q.add_argument('source',type=Path);q.add_argument('dest',type=Path);q.add_argument('--segment',type=int,required=True);q.add_argument('--target',type=float,required=True)
 q=sub.add_parser('audit');q.add_argument('root',type=Path);q.add_argument('--segment',type=int,required=True);q.add_argument('--target',type=float,required=True)
 a=p.parse_args()
 if a.op=='patch':patch(a.staged)
 elif a.op=='prepare':prepare(a.source,a.dest,a.segment,a.target)
 else:audit(a.root,a.target,a.segment)

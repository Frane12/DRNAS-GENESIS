#!/usr/bin/env python3
"""Actual native archived RK4 refinement of K4 self-work and direct K2 mixed residual.
Input pinned original solver .py followed by the authorized local original archive ZIP(s).
New nodes accepted only when the exact stored history SHA matches. Nonuniform clustering;
Hermite uses true instantaneous Q' and is not an interval certificate."""
import hashlib,io,zipfile,csv,json,pathlib,sys,importlib.util
import numpy as np
from scipy.integrate import simpson
SOLVER_SHA='27f1b9a32225539659429a37ae0963d9b42676f153ef014526ff6dbc89bcb7ce'
ARCHIVES={
'0607aac186e4c5ca20ace438048ebd4ce31320508b5e7c18b55f995fe3578c06':'N320-primary',
'880b7dd0be2a23fc135222a8d24ea85ebbe991f794ea0cc956d83fc7085fa31d':'N320-half',
'74260996bd7ef00491fcb5689001322aee621be390e6e3af6a55bb944eadec05':'N352-spatial'}
def sha(x):return hashlib.sha256(x).hexdigest()
solver=pathlib.Path(sys.argv[1]);assert sha(solver.read_bytes())==SOLVER_SHA
spec=importlib.util.spec_from_file_location('pinned_refinement',solver);old=importlib.util.module_from_spec(spec);spec.loader.exec_module(old)
def audit(path):
 data=pathlib.Path(path).read_bytes();digest=sha(data);assert digest in ARCHIVES
 z=zipfile.ZipFile(io.BytesIO(data));status=json.loads(z.read('status.json'));summary=json.loads(z.read('summary.json'))
 assert status['status']=='first numerical doubling reached' and summary['all_accepted_sha_verified']
 g=old.Grid(status['N']);nu=old.NU;k=g.k;l=g.l
 native_bytes=z.read('history_native.csv');hist=list(csv.DictReader(io.StringIO(native_bytes.decode())))
 R=float(hist[0]['Z'])/2;mapping={r['sha']:i for i,r in enumerate(hist)}
 def inner(x,y):return g.inner(g.sparse(x),g.sparse(y))
 def L(x):return l*x
 def curl(u):return np.stack([1j*(k[1]*u[2]-k[2]*u[1]),1j*(k[2]*u[0]-k[0]*u[2]),1j*(k[0]*u[1]-k[1]*u[0])])
 def cross(a,b):return np.cross(a,b,axisa=0,axisb=0,axisc=0)
 def diag(u):
  F=g.Nforce(u);ut=F-nu*L(u);Y=inner(L(u),F)-nu*inner(L(u),L(u))
  v=u*(l>16);a=ut*(l>16);fv=g.Nforce(v)
  p4=inner(L(v),fv);d4=nu*inner(L(v),L(v));q4=p4-d4
  df=g.fr(cross(g.inv(a),g.inv(curl(v)))+cross(g.inv(v),g.inv(curl(a))))
  q4p=inner(L(a),fv)+inner(L(v),df)-2*nu*inner(L(v),L(a))
  lo=u*(l<=4);v=u-lo;fv=g.Nforce(v);q2=inner(L(v),fv)-nu*inner(L(v),L(v))
  lowP=inner(L(lo),F);lowD=nu*inner(L(lo),L(lo))
  mixedH=inner(L(v),g.fr(cross(g.inv(lo),g.inv(curl(lo)))+cross(g.inv(lo),g.inv(curl(v)))+cross(g.inv(v),g.inv(curl(lo)))))
  direct=lowP+mixedH-lowD
  return dict(Y=Y,Q4=q4,Q4p=q4p,Q2=q2,directK2=direct,mixedH=mixedH,lowP=lowP,lowD=lowD,subtractionError=direct-(Y-q2),lowE=inner(lo,lo)/2,lowZ=inner(L(lo),lo)/2)
 rows={};manifest=[];mismatches=[]
 originals=sorted([f for f in z.namelist() if f.startswith('sample_')])+['last_accepted.npz']
 def load(name):
  a=np.load(io.BytesIO(z.read(name)));assert old.digest(a['u'])==str(a['sha']) and np.array_equal(a['k'],g.kflat)
  return g.loadflat(a['u']),float(a['t']),str(a['sha'])
 def add(t,u,hsh,i,origin):
  if t not in rows:rows[t]=dict(t=t,sha=hsh,native_index=i,origin=origin,**diag(u))
 # Insert actual original nodes first, so terminal duplicate handled explicitly.
 for name in originals:
  u,t,hsh=load(name);i=mapping[hsh];assert abs(float(hist[i]['t'])-t)<1e-14
  add(t,u,hsh,i,'original_sample')
 # Replay actual next TWO steps from each anchor; all remaining after .06045.
 for name in originals:
  u,t,hsh=load(name);i=mapping[hsh];nmax=len(hist)-1-i if abs(t-.06045)<1e-12 else min(2,len(hist)-1-i)
  for n in range(1,nmax+1):
   ii=i+n;u,_,_=g.step(u,float(hist[ii]['h']));expected=hist[ii]['sha'];actual=old.digest(g.sparse(u))
   if actual!=expected:
    mismatches.append(dict(anchor=name,index=ii,expected=expected,actual=actual));break
   tt=float(hist[ii]['t']);manifest.append([ii,actual]);add(tt,u,actual,ii,'native_replay')
 # Bracket left normally already present via tail; retain as actual archive control if not.
 if 'bracket_left.npz' in z.namelist():
  ul,tl,sl=load('bracket_left.npz');i=mapping.get(sl)
  add(tl,ul,sl,i,'bracket_left')
 if 'late_actual.npz' in z.namelist():
  ua,ta,sa=load('late_actual.npz');ur,_,_=g.step(ul,ta-tl);sr=old.digest(g.sparse(ur))
  if sr==sa:manifest.append([None,sr]);add(ta,ur,sr,None,'fractional_replay')
  else:mismatches.append(dict(anchor='late_actual',expected=sa,actual=sr))
 manifest.sort(key=lambda pair: float(hist[pair[0]]['t']) if pair[0] is not None else ta)
 rows=sorted(rows.values(),key=lambda r:r['t']);coarse=[r for r in rows if r['origin']=='original_sample' or r['native_index']==len(hist)-1]
 def budget(rr):
  t=np.array([r['t'] for r in rr]);cols=['Y','Q2','Q4','directK2','mixedH','lowP','lowD'];ys=np.array([[r[k] for k in cols] for r in rr])
  v=ys[:,2];dq=np.array([r['Q4p'] for r in rr]);h=np.diff(t)
  return dict(n=len(rr),cols=cols,trap=(np.trapezoid(ys,x=t,axis=0)/R).tolist(),simpson=(simpson(ys,x=t,axis=0)/R).tolist(),K4_Hermite=float(np.sum(h*(v[:-1]+v[1:])/2+h*h*(dq[:-1]-dq[1:])/12)/R))
 return dict(label=ARCHIVES[digest],archive_sha256=digest,solver_sha256=SOLVER_SHA,
  history_sha256=sha(native_bytes),dt_sha256=sha(np.asarray([float(r['h']) for r in hist[1:]],dtype='<f8').tobytes()),
  N=status['N'],shape=g.shape,cut=g.cut,nu=nu,R=R,native_steps=len(hist)-1,
  original=budget(coarse),expanded=budget(rows),mismatches=mismatches,manifest=manifest,manifest_sha256=sha(json.dumps(manifest,separators=(',',':')).encode()),rows=rows,
  status='REFINE_Q')
for path in sys.argv[2:]:print(json.dumps(audit(path),separators=(',',':'),default=lambda x:x.item()),flush=True)

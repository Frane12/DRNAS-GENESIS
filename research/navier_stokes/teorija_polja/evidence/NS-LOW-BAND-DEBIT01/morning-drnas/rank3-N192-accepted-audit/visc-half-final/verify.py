
"""Read-only ZIP SHA/CRC, checkpoint, and accepted-row audit (no evolution)."""
import zipfile,hashlib,io,csv,json,pathlib,numpy as np
from scipy import fft
def sha(data):return hashlib.sha256(data).hexdigest()
def sha_file(path):
 h=hashlib.sha256()
 with open(path,'rb') as f:
  for x in iter(lambda:f.read(1024*1024),b''):h.update(x)
 return h.hexdigest()
def row_num(r):
 out={}
 for k,v in r.items():
  try:out[k]=float(v)
  except (ValueError,TypeError):out[k]=v
 out['accepted']=str(r['gate_pass']).lower()=='true'
 if 'E' in out:
  out['K']=out['H']-.05*out['Z']**2/(2*out['E'])
  out['EZ']=out['E']*out['Z']
 return out
def checkpoint(b,row,expected,verify_full=True):
 with np.load(io.BytesIO(b),allow_pickle=False) as d:
  meta={k:d[k].item() for k in ['n','cut','t','nu','J','E_loss','E0']}
  assert meta['n']==192 and meta['cut']==63
  assert abs(meta['t']-row['t'])<1e-12 and abs(meta['nu']-.05)<1e-15
  assert abs(meta['J']-row['J'])<1e-14 and abs(meta['E_loss']-row['E_loss'])<1e-12
  u=d['u'];N=meta['n'];cut=meta['cut']
  assert tuple(u.shape)==(3,N,N,N//2+1)
  k=np.fft.fftfreq(N,1/N).round().astype(int)
  K=np.array(np.broadcast_arrays(k[:,None,None],k[None,:,None],np.arange(N//2+1)[None,None,:]))
  k2=(K*K).sum(0);W=np.ones_like(k2);W[:,:,1:-1]=2
  e=np.sum(np.abs(u)**2,axis=0)*W
  E=.5*np.sum(e);Z=np.sum(k2*e);A=np.sum(k2*k2*e)
  tail=np.max(np.abs(K),axis=0)>=int(np.ceil(.8*cut))
  tail_D=np.sum((k2*k2*e)[tail])/A
  div=np.sum(W*np.abs(np.sum(K*u,axis=0))**2)/Z
  Wout=float(np.sum(e[np.max(np.abs(K),axis=0)>cut]))
  assert Wout<1e-20
  r=dict(meta=meta,E=float(E),Z=float(Z),A=float(A),tail_D=float(tail_D),div=float(div),outside_support_energy=Wout,checkpoint_sha256=sha(b))
  assert r['checkpoint_sha256']==expected
  for f in ['E','Z','A','tail_D']:assert abs(r[f]-row[f])<1e-9*max(1.,abs(row[f]))
  assert meta['E0']==221 and abs(E+meta['E_loss']-221)<1e-7
  if verify_full:
   cross=lambda a,b:np.stack([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
   ur=fft.irfftn(u,s=(N,)*3,axes=(1,2,3),norm='forward',workers=1)
   om=fft.irfftn(1j*cross(K,u),s=(N,)*3,axes=(1,2,3),norm='forward',workers=1)
   ar=fft.irfftn(k2*u,s=(N,)*3,axes=(1,2,3),norm='forward',workers=1)
   # P=<a,u×ω>; 3cut<N gives exact retained-mode triple quadrature,
   # projection can be omitted in this pairing with solenoidal a.
   P=float(np.mean(np.sum(ar*cross(ur,om),axis=0)));D=.05*A;H=P-D;Q=2*E*H/(.05*Z**2);Kval=H-.05*Z**2/(2*E)
   r.update(P=P,D=float(D),H=float(H),Q=float(Q),K=float(Kval))
   for f in ['P','D','H','Q','K']:assert abs(r[f]-row[f])<1e-9*max(1.,abs(row[f]))
  return r
def audit(path,lane,parent_manifest,full=True):
 with zipfile.ZipFile(path) as z:
  assert z.testzip() is None
  files=z.namelist();assert len(files)==len(set(files))
  shas={n.split()[1]:n.split()[0] for n in z.read(lane+'/SHA256SUMS').decode().splitlines() if n.strip()}
  assert set(shas)=={n[len(lane)+1:] for n in files if n!=lane+'/SHA256SUMS'}
  for f,expected in shas.items():
   h=hashlib.sha256()
   with z.open(lane+'/'+f) as q:
    for s in iter(lambda:q.read(1024*1024),b''):h.update(s)
   assert h.hexdigest()==expected,(f,h.hexdigest(),expected)
  report=json.loads(z.read(lane+'/report.json'))
  parent=next(x for x in parent_manifest if x['id']==report['artifact_id'])
  assert report['artifact_zip_sha256']==parent['zip_sha256'] and report['anchor_sha256']==parent['accepted_checkpoint_sha256'] and report['anchor_t']==parent['accepted_checkpoint_time']==.08
  rows=[];checks=[]
  for i,seg in enumerate(report['segments']):
   stem='segment_%02d'%i
   csvrows=list(csv.DictReader(io.StringIO(z.read(lane+'/'+stem+'.csv').decode())))
   rr=list(map(row_num,csvrows));aa=[r for r in rr if r['accepted']];ff=[r for r in rr if not r['accepted']]
   assert aa and all(r['tail_D']<=1e-4 and r['B_out']<=1e-4 and abs(r['energy_balance_relative'])<=1e-5 for r in aa)
   assert seg['accepted_last']==[r for r in csvrows if str(r['gate_pass']).lower()=='true'][-1]
   if ff:
    assert ff[0]['tail_D']>1e-4 and seg['first_failed_gate']==[r for r in csvrows if str(r['gate_pass']).lower()!='true'][0]
   else:assert seg['first_failed_gate'] is None
   row=aa[-1];cb=z.read(lane+'/'+stem+'_accepted.npz')
   checks.append(checkpoint(cb,row,seg['checkpoint_sha256'],verify_full=full))
   rows+=rr
  # duplicated segment boundary row is the same accepted sample
  unique={}
  for r in rows:
   if r['t'] in unique:assert r==unique[r['t']]
   unique[r['t']]=r
  accepted=[r for r in unique.values() if r['accepted']];failed=[r for r in unique.values() if not r['accepted']]
  assert report['stop']=='GATE' and failed
  return dict(lane=lane,artifact_zip_sha256=sha_file(path),bytes=pathlib.Path(path).stat().st_size,files=shas,zip_crc='PASS',parent=parent,report=report,accepted=accepted,failed=failed,checkpoints=checks)
def compare(a,b):
 aa={r['t']:r for r in a['accepted']};bb={r['t']:r for r in b['accepted']}
 keys=['E','Z','A','P','D','H','K','Q','Qprime','Hprime','Pprime_strain','Pprime_pressure','Pprime_visc','Dprime','J','EZ','tail_D','B_out']
 out=[]
 for t in sorted(set(aa)&set(bb)):
  u,v=aa[t],bb[t]
  out.append(dict(t=t,primary={k:u[k] for k in keys},half={k:v[k] for k in keys},abs_diff={k:abs(u[k]-v[k]) for k in keys},rel_diff={k:abs(u[k]-v[k])/max(abs(u[k]),abs(v[k]),1e-300) for k in keys}))
 return dict(common=out,max_rel={k:max(r['rel_diff'][k] for r in out) for k in keys},max_abs={k:max(r['abs_diff'][k] for r in out) for k in keys})
if __name__=='__main__':
 import sys
 p=json.load(open(sys.argv[1]));a=audit(sys.argv[2],'visc-primary',p);b=audit(sys.argv[3],'visc-half',p)
 print(json.dumps(dict(primary=a,half=b,comparison=compare(a,b)),separators=(',',':')))

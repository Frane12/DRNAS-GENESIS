import zipfile,hashlib,io,json,csv,numpy as np,pathlib
import sys
p=pathlib.Path(sys.argv[1])
items=[(17758674033,'low-half','2092bd0bc5eceb7451f451804c03c9bf7c801eb6e09bcb7e6910771f2081aa16'),(17758943244,'visc-primary','ff9e40fea4268591074283f1200b1aa107fe3efe93f8c285335f2e01a5fd09cd')]
for id,lane,sha in items:
 f=p/(str(id)+'.zip')
 with open(f,'rb') as ff:assert hashlib.file_digest(ff,'sha256').hexdigest()==sha
 with zipfile.ZipFile(f) as z:
  m=z.read(lane+'/SHA256SUMS').decode();h={}
  for line in m.splitlines():
   expected,name=line.split(None,1);name=name.strip()
   with z.open(lane+'/'+name) as stream:actual=hashlib.file_digest(stream,'sha256').hexdigest()
   assert actual==expected,(name,actual,expected);h[name]=actual
  report=json.loads(z.read(lane+'/report.json'));segs=[]
  for seg in report['segments']:
   i=len(segs);tag='segment_%02d'%i
   rows=list(csv.DictReader(io.StringIO(z.read(lane+'/'+tag+'.csv').decode())))
   a=[r for r in rows if r['gate_pass']=='True'];g=[r for r in rows if r['gate_pass']=='False']
   assert a[-1]=={k:str(v) for k,v in seg['accepted_last'].items()} or float(a[-1]['t'])==float(seg['accepted_last']['t'])
   assert (not g) or g[0]['t']==seg['first_failed_gate']['t']
   assert h[tag+'_accepted.npz']==seg['checkpoint_sha256']
   with np.load(io.BytesIO(z.read(lane+'/'+tag+'_accepted.npz'))) as ck:
    meta={k:float(ck[k]) for k in ['n','cut','t','nu','J','E_loss','E0']};u=ck['u']; n=int(meta['n']);cut=int(meta['cut'])
    px=np.fft.fftfreq(n,1/n).round();zz=np.arange(n//2+1);k2=px[:,None,None]**2+px[None,:,None]**2+zz[None,None,:]**2;wt=np.ones(n//2+1);wt[1:-1]=2
    power=np.abs(u[0])**2+np.abs(u[1])**2+np.abs(u[2])**2
    E=float(np.sum(power*wt))/2;Z=float(np.sum(power*wt*k2));A=float(np.sum(power*wt*k2*k2))
    outside=np.maximum(np.maximum(np.abs(px[:,None,None]),np.abs(px[None,:,None])),zz[None,None,:])>cut
    assert np.max(np.abs(u[:,outside]))<1e-14 and np.isfinite(u).all()
    assert abs(E-float(a[-1]['E']))<1e-7*E and abs(Z-float(a[-1]['Z']))<1e-7*Z
    meta.update(E=E,Z=Z,A=A,checkpoint_sha=h[tag+'_accepted.npz'])
   segs.append(dict(meta=meta,rows=rows,firstFailed=g[0] if g else None,lastAccepted=a[-1],status=seg['status']))
  print(json.dumps(dict(id=id,lane=lane,sha=sha,manifest=h,report=report,segments=segs)),flush=True)

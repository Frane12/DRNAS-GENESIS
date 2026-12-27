import sys,subprocess,hashlib,zipfile,io,json,csv,math
import numpy as np
url=sys.argv[1]
expected='30af94d45eb652e8f0cc99addf58816c1c613e7c71291e354d078e356d3bb0cf'
raw=subprocess.check_output(['curl','-fsSL','--retry','2','--max-time','240',url])
sha=hashlib.sha256(raw).hexdigest();assert sha==expected,(len(raw),sha)
assert len(raw)==227000807
with zipfile.ZipFile(io.BytesIO(raw)) as z:
 names=z.namelist();files=[x for x in names if not x.endswith('/')]
 assert len(files)==len(set(files))
 manifest={}
 for line in z.read('SHA256SUMS').decode().splitlines():
  dig,name=line.split(None,1);name=name.lstrip('*').removeprefix('./')
  assert name not in manifest and name!='SHA256SUMS';manifest[name]=dig
 assert set(manifest)==set(files)-{'SHA256SUMS'},(set(manifest)^set(files))
 for name,dig in manifest.items():
  with z.open(name) as f:actual=hashlib.file_digest(f,'sha256').hexdigest()
  assert actual==dig,(name,actual,dig)
 def read(name):return z.read(name).decode()
 def rows(name):return list(csv.DictReader(io.StringIO(read(name))))
 p=json.loads(read('parent.json'));run=json.loads(read('lane/run.json'));summ=json.loads(read('segment-summary.json'))
 g=rows('lane/global.csv');s=rows('lane/signed.csv');b=rows('lane/sector.csv');j=rows('G-Jplus-sector.csv');steps=rows('lane/steps.csv')
 assert len(g)==len(s)==len(b)==len(j)>0 and all(r['eligible']=='True' for r in g)
 assert p['source_sha256']=='c5e15a3e02652813351771ee3e4b97658879764c10cf2cde9d59a45b9ec75bf8'
 assert p['t']==2.8 and p['step']==6602 and p['source_n']==192 and p['embedded']['n']==256
 assert run['termination']=='horizon' and int(read('solver.exit').strip())==0 and summ['continue_segment']
 assert float(g[0]['t'])==p['t'] and int(g[0]['step'])==p['step']
 assert all(x['eligible']=='True' and float(x['tail_D'])<=.05 and float(x['tail_Z'])<=.01 for x in steps)
 assert all(float(x['dt'])<=.5*min(.004,float(x['advective_limit']),float(x['diffusive_limit']))+1e-12 and float(x['dt'])>0 for x in steps)
 assert len(steps)==int(g[-1]['step'])-int(g[0]['step'])
 assert all(int(x['step'])==p['step']+i+1 for i,x in enumerate(steps))
 for a,x,y,v in zip(g,s,b,j):
  assert float(a['t'])==float(x['t'])==float(y['t'])==float(v['t'])
  H=float(a['H']);assert abs(H-float(y['H_A'])-float(y['H_B_minus_d0']))<1e-8
  assert abs(float(y['H_B'])-float(y['d0'])-float(y['H_B_minus_d0']))<1e-8
  assert abs(float(x['D_omega_mag'])+float(x['D_omega_dir'])-float(a['D']))<1e-9
 quick=dict(type='verified_manifest_and_scalar',zip_sha256=sha,zip_bytes=len(raw),manifest=manifest,files=len(files),parent=p,run=run,segment_summary=summ,global_rows=g,signed_rows=s,sector_rows=b,clock_rows=j,steps=dict(count=len(steps),first=steps[0],last=steps[-1],max_tail_D=max(float(x['tail_D']) for x in steps),max_tail_Z=max(float(x['tail_Z']) for x in steps),all_eligible=True),
            stderr=read('solver.stderr.log'),stdout=read('solver.stdout.log'),environment=read('environment.txt'))
 print(json.dumps(quick),flush=True)
 def checkpoint(name):
  with np.load(io.BytesIO(z.read(name)),allow_pickle=False) as ck:
   h=ck['h'];n=int(ck['n']);K=int(ck['K']);nu=float(ck['nu']);t=float(ck['t']);M=float(ck['M']);step=int(ck['step']);factor=float(ck['factor']);mdt=float(ck['max_dt'])
  assert n==256 and K==84 and nu==.00265 and factor==.5 and mdt==.004
  assert h.shape==(3,n,n,n//2+1) and np.isfinite(h).all()
  k=np.fft.fftfreq(n,1/n).round();kz=np.fft.rfftfreq(n,1/n).round()
  ks=[k[:,None,None],k[None,:,None],kz[None,None,:]];k2=sum(x*x for x in ks)
  mask=np.logical_and.reduce(np.broadcast_arrays(*(abs(x)<=K for x in ks)))
  norm=np.linalg.norm(h);leak=np.linalg.norm(h[:,~mask])/norm;div=np.linalg.norm(sum(ks[i]*h[i] for i in range(3)))/norm
  assert leak<2e-13 and div<2e-11
  e=np.sum(abs(h)**2,axis=0)*np.where((kz==0)|(kz==n/2),1.,2.)/n**6;Z=k2*e;D=k2*Z;hi=k2>(.8*K)**2
  r=dict(t=t,step=step,M=M,E=.5*float(e.sum()),Z=.5*float(Z.sum()),D=nu*float(D.sum()),tail_Z=float(Z[hi].sum()/Z.sum()),tail_D=float(D[hi].sum()/D.sum()),relative_divergence=div,mask_leak=leak,sha256=manifest[name])
  assert r['tail_Z']<=.01 and r['tail_D']<=.05 and M>=r['Z']*(1-2e-13)
  expected=summ['preserved_checkpoints'][name.split('/')[-1]]
  assert r['sha256']==expected['sha256'] and r['step']==expected['step'] and r['t']==expected['t']
  assert max(abs(r[k]-expected[k])/max(1.,abs(r[k])) for k in ('E','Z','D','tail_Z','tail_D'))<1e-12
  return r
 check={name:checkpoint(name) for name in ('lane/latest-eligible-anchor.npz','lane/latest-eligible-step.npz')}
 print(json.dumps(dict(type='independent_native_checkpoint_recompute',checkpoints=check)),flush=True)

"""Independent diagnostic replay from original HELICAL52/51 artifacts (not PDE replay)."""
from pathlib import Path
import hashlib,zipfile,json,math,sys
base=Path(sys.argv[1]) if len(sys.argv)>1 else Path('/mnt/data')
expected={16746450424:'f16423a14d855429316c6fae482828d25d773f679c78039c0b1510f44b82b51e',16747961474:'5e8e8d545cfe40a55362d33082ad10a61cfb2636ad5deda630cc4906d90335bf',16744467212:'d0c27491b49ea46a40584c662d3436debb1d02e1a866816779371ece36a0a1f2',16749365223:'3b6fed37c377b241846e521a249983aabadaaf754d1fe623e69b86c564afff61',16745196205:'d058efd480a98e55b2af6a43c6f10629f42907c6c29284d433465d90cfecd2c5',16748475636:'3ae17e215c4877605633ac247a1bd752405aad679b50371a3ff511427d3935e6',16746935207:'e250a55555c0aa54fd404bdf997752c5daaaba5ff21f14f1ad1c5be4e28b6b18',16749020356:'e88b75da614e86a847424bf4059ed84123913caa715a806721c392cf09d904fb'}
inputhash='ee5fd29564fe857896999a9378f74d69541f2ff735dd76883a73dd4ee259d4fe'
profiles={};comp=None;sha={};rows=0;algebra=0;maxdef=0.;maxint=0.;maxmatch=0.
for i,dig in expected.items():
 p=base/('helical52_comparison.zip' if i==16749020356 else f'helical54_{i}.zip')
 assert hashlib.sha256(p.read_bytes()).hexdigest()==dig,i
 with zipfile.ZipFile(p) as z:
  assert z.testzip() is None
  assert len(z.namelist())==1
  raw=z.read(z.namelist()[0]);sha[str(i)]={'zip_sha256':dig,'raw_sha256':hashlib.sha256(raw).hexdigest(),'member':z.namelist()[0]}
  d=json.loads(raw)
  if i==16744467212:assert sha[str(i)]['raw_sha256']==inputhash;continue
  if i==16749020356:comp=d;continue
  s=d['summary'];key=s['case'],s['n'];assert key not in profiles;profiles[key]=d
  if key[0]=='H12':assert s['input_sha256']==inputhash
  a=d['rows'];rows+=len(a);assert len(a)==s['sample_count'];assert all(x['t']<y['t'] for x,y in zip(a,a[1:]));assert a[0]['t']==0 and abs(a[-1]['t']-s['T'])<1e-12
  nu=s['nu']
  for x in a:
   p,m=x['sector'];kp,km=p['K'],m['K'];B=x['B'];kh=4*kp*km/(kp+km) if kp+km else 0;pair=4*min(p['B']*kp,m['B']*km)/B if B else 0
   scale=max(1.,abs(x['Pc']),B,x['Krad'],kh,pair)
   ds=[abs(kh-x['Kh']),abs(pair-x['Kpair']),abs(min(pair,x['Krad'])-x['Kmin']),max(0.,pair-kh),abs(x['Pc']-2*p['J']),abs(x['Pc']-2*m['J']),abs(x['Cprime']-(x['Pc']-2*nu*B)),max(0.,x['Cprime']+nu*B-x['Kmin']/(2*nu)),max(0.,max(x['Pc'],0)**2-2*B*pair)]
   assert max(ds)<1e-9*scale,(key,x['t'],ds)
   algebra+=len(ds);maxdef=max(maxdef,max(ds))
  for k,v in s['sampled_integrals'].items():
   t=math.fsum((y['t']-x['t'])*(x[k]+y[k])/2 for x,y in zip(a,a[1:]))
   maxint=max(maxint,abs(t-v));assert abs(t-v)<=1e-10*max(1.,abs(v))
metrics=('E','C','Z','B','Pc','Cprime','Krad','Kh','Kpair','Kmin','minority_Z','Kfull');out={}
for name,n in [('H12',64),('wideA',48),('wideB',48)]:
 lo,hi=profiles[name,n],profiles[name,96];a,b=lo['rows'],hi['rows'];assert len(a)==len(b)
 assert all(x['cell']==y['cell'] and abs(x['t']-y['t'])<1e-12 for x,y in zip(a,b))
 diff={k:max(abs(x[k]-y[k]) for x,y in zip(a,b))/max(1e-12,max(abs(y[k]) for y in b)) for k in metrics}
 edge=max(y['edgeJ'] for y in b);eold=max(x['edgeJ'] for x in a)
 s=hi['summary'];ratio=s['sampled_integrals']['Kmin']/s['sampled_integrals']['Krad'];
 defects=[abs(v-comp['cases'][name]['space'][k]) for k,v in diff.items()]+[abs(edge-s['edgeJ_max']),abs(ratio-s['relative_combined_to_radial'])];maxmatch=max(maxmatch,max(defects));assert max(defects)<1e-12
 out[name]=dict(max_space=max(diff.values()),edge96=edge,edge_old=eold,Kmin_over_Krad=ratio,spatial_pass=max(diff.values())<=.05 and max(edge,eold)<=.05,temporal96='NOT_RUN')
summary=dict(scope='archived sampled T3 diagnostics only; no independent PDE integration or continuous residual',zip_checks=len(sha),raw_hashes=sha,rows=rows,scalar_checks=algebra,max_scalar_defect=maxdef,max_integral_defect=maxint,max_comparison_defect=maxmatch,cases=out)
print(json.dumps(summary,indent=2));Path(__file__).with_name('helical52_replay.json').write_text(json.dumps(summary,indent=2)+'\n')

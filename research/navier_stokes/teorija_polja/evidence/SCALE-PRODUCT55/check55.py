"""Rational scale-product proof regressions and independent HELICAL54 archive replay.
Run in this directory with the four named archives. No new PDE integration.
"""
from fractions import Fraction as F
from random import Random
from pathlib import Path
import hashlib, json, math, zipfile, sys

ROOT=Path(__file__).resolve().parent
rho=F(1,16)
rng=Random(5501)
controls=0
max_def=F(0)
for i in range(1000):
    k0=F(rng.randint(1,15),rng.randint(1,9))
    nu2=F(rng.randint(1,10),rng.randint(1,20))
    # Atoms represent an arbitrary nonnegative radial mass, not NS solutions.
    atoms=[]
    for _ in range(16):
        n=rng.randrange(12)
        r=k0*4**n*F(rng.randint(1,8),2)
        m=F(rng.randint(0,20),rng.randint(1,20))*F(1,16**n)
        atoms.append((r,m))
    g=sum((r*r*m for r,m in atoms if r>=2*k0),F(0))
    fs=lambda k:sum((m/2 for r,m in atoms if r>=k),F(0))
    x0=F(rng.randint(0,50),10); x=x0; p=F(1); weight=F(0); budget=F(0)
    for j in range(12):
        k=k0*4**j
        a=F(rng.randint(1,10),4)
        eps=4*k*(1-rho)*fs(2*k)/nu2
        p*=a
        weight+=k*k*fs(2*k)
        budget+=eps/p
        x=a*x+eps
        assert p>=F(1,4)**(j+1)
        assert weight<=F(2,15)*g
        assert budget<=2*g/(k0*nu2)
        assert x==p*(x0+budget)
        assert x<=p*(x0+2*g/(k0*nu2))
        controls+=5
        max_def=max(max_def,abs(x-p*(x0+budget)))
# Strict per-scale condition fails on alternating factors; product criterion passes.
p=F(1); alt=[]
for j in range(20):
    a=(F(1,2),F(3,2))[j%2];p*=a;alt.append(str(p))
assert p==F(3,4)**10 and F(3,2)>1
alt_final=str(p)
# Borderline mean a=1 alone does not force decay: a=1 and eps=0 admits x=1.
assert F(1)*F(1)+0==1

rational={'fixtures':1000,'assertions':controls,'recurrence_defect':str(max_def),'alternating_product_after_20':alt_final,'alternating_products':alt}
if '--rational-only' in sys.argv:
    print(json.dumps(rational,indent=2));sys.exit(0)

# Actual CI archives, not new independent DNS trajectories.
expected={16749365223:'3b6fed37c377b241846e521a249983aabadaaf754d1fe623e69b86c564afff61',16744467212:'d0c27491b49ea46a40584c662d3436debb1d02e1a866816779371ece36a0a1f2',16756541893:'b12bbe30ee08fd1f6404df0c11c514cc7cab062edb647c758f04ba05ffc4868c',16749020356:'e88b75da614e86a847424bf4059ed84123913caa715a806721c392cf09d904fb'}
archives={}; data={}
for i,h in expected.items():
    path=ROOT/('helical52_comparison.zip' if i==16749020356 else f'helical54_{i}.zip')
    assert hashlib.sha256(path.read_bytes()).hexdigest()==h
    with zipfile.ZipFile(path) as z:
        assert z.testzip() is None
        archives[str(i)]={'zip_sha256':h,'members':{n:hashlib.sha256(z.read(n)).hexdigest() for n in z.namelist()}}
        data[i]={n:json.loads(z.read(n)) for n in z.namelist()}
initialhash='ee5fd29564fe857896999a9378f74d69541f2ff735dd76883a73dd4ee259d4fe'
assert list(archives['16744467212']['members'].values())==[initialhash]
assert list(archives['16749365223']['members'].values())==['606babc39c0e6fcca0457a89c5a80fa2ea244d5f28371fa75c0ae7c63bdfdd75']
a=next(iter(data[16749365223].values())); b=data[16756541893]['result-H12-96-2.json']; saved=data[16756541893]['comparison54.json']; spatial=next(iter(data[16749020356].values()))
s,t=a['summary'],b['summary'];u,v=a['rows'],b['rows']
assert s['input_sha256']==t['input_sha256']==initialhash and s['n']==t['n']==96 and s['nu']==t['nu']==.005 and s['T']==t['T']==50/9
assert s['dt']==2*t['dt'] and s['refine']==1 and t['refine']==2
assert len(u)==len(v)==37 and all(x['cell']==y['cell'] and abs(x['t']-y['t'])<1e-12 for x,y in zip(u,v))
checks=0;max_scalar=0.;max_integral=0.
for d in (a,b):
    rows=d['rows'];ss=d['summary'];nu=ss['nu']
    assert rows[0]['t']==0 and abs(rows[-1]['t']-ss['T'])<1e-12
    assert all(x['t']<y['t'] for x,y in zip(rows,rows[1:]))
    for x in rows:
        p,m=x['sector'];kp,km=p['K'],m['K'];B=x['B']
        kh=4*kp*km/(kp+km) if kp+km else 0.
        pair=4*min(p['B']*kp,m['B']*km)/B if B else 0.
        defects=[abs(kh-x['Kh']),abs(pair-x['Kpair']),abs(min(pair,x['Krad'])-x['Kmin']),max(0.,pair-kh),abs(x['Pc']-2*p['J']),abs(x['Pc']-2*m['J']),abs(x['Cprime']-(x['Pc']-2*nu*B)),max(0.,x['Cprime']+nu*B-x['Kmin']/(2*nu)),max(0.,max(x['Pc'],0)**2-2*B*pair)]
        assert max(defects)<1e-9*max(1.,abs(x['Pc']),B,x['Krad'],kh,pair)
        checks+=len(defects);max_scalar=max(max_scalar,max(defects))
    for k,target in ss['sampled_integrals'].items():
        integral=math.fsum((y['t']-x['t'])*(x[k]+y[k])/2 for x,y in zip(rows,rows[1:]))
        max_integral=max(max_integral,abs(integral-target));assert abs(integral-target)<1e-10*max(1.,abs(target))
keys=('E','C','Z','B','Pc','Cprime','Krad','Kh','Kpair','Kmin','minority_Z','Kfull')
diff={k:max(abs(x[k]-y[k]) for x,y in zip(u,v))/max(1e-12,max(abs(y[k]) for y in v)) for k in keys}
edge=max(x['edgeJ'] for x in u+v)
assert max(abs(diff[k]-saved['metrics'][k]) for k in keys)<1e-15
assert abs(edge-saved['edge_both'])<1e-15
assert max(diff.values())<=.02 and edge<=.05 and saved['temporal_pass']
assert spatial['cases']['H12']['spatial_screen']=='SAMPLED_QUALIFIED'
ratio=t['sampled_integrals']['Kmin']/t['sampled_integrals']['Krad']
res={'scope':'conditional R3 scale-product theorem; rational abstract controls; sampled periodic archive audit only','rational':rational,'helical54':{'run':49293780681,'jobs':'2/2 success','zip_count':len(archives),'archives':archives,'sampled_states':len(u)+len(v),'scalar_checks':checks,'max_scalar_defect':max_scalar,'max_integral_defect':max_integral,'temporal_metrics':diff,'max_temporal':max(diff.values()),'spatial_max':max(spatial['cases']['H12']['space'].values()),'edge_both':edge,'Kmin_over_Krad':ratio,'temporal_pass':True,'spatial_pass':True,'fine_sampled_integrals':t['sampled_integrals'],'C_growth_samples':t['C_growth_samples'],'H12_full_certificate':'OPEN','wideA_B':'REFINEMENT_REQUIRED'},'global_R3':'OPEN'}
(ROOT/'summary55.json').write_text(json.dumps(res,indent=2)+'\n')
print(json.dumps({k:v if k!='helical54' else {k2:v2 for k2,v2 in v.items() if k2 not in ('archives','temporal_metrics','fine_sampled_integrals')} for k,v in res.items()},indent=2))

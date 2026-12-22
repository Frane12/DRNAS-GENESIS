"""GEOMETRIC-EFFICIENCY23: archive-only compatibility-gated replay."""
import argparse,csv,hashlib,io,json,math,zipfile
from pathlib import Path
IDS={
'R96':(17557072848,'35c59a5f8f4bd57a75572a5c07bac1380017f676429677e863e5af2240aa77c2'),
'R96_dt2':(17564436574,'66d4ad54f03d7e148f08774ba07733f8df6dd43112f600c86c40fc825045ea57'),
'G128':(17308616561,'b6b5a238bb82238e42d7f22631867756e6bc983d33178d2299ad20ad65e38a10'),
'G192':(17314470683,'6fe26d0e9877856aaa1de63b326b8dbfd0d8df62e1794cc22f354ba37fc76cb2'),
'REF_E0':(16982667320,'0a25e1040805c9071a2550a58b12af06f3b3baabcdc618acd89b53f7c4da40ee')}
def archive(b,k):
    assert hashlib.sha256(b).hexdigest()==IDS[k][1]
    z=zipfile.ZipFile(io.BytesIO(b));assert z.testzip() is None
    return z
def pick(z,s):
    names=[n for n in z.namelist() if n.endswith(s)];assert len(names)==1,(s,names)
    return z.read(names[0])
def load(z,k,e0=None):
    rows=[]
    if k.startswith('R'):
        d=json.loads(pick(z,'local-temporal.json'));nu=d['nu']
        assert d['source_hash']==e0['input_sha256'] and nu==e0['nu']
        src=[]
        for r in csv.DictReader(io.StringIO(pick(z,'local-temporal.csv').decode())):
            assert r.pop('near_active') in ('True','False')
            src.append({k:float(v) for k,v in r.items() if v!=''})
        for r in (r for r in src if r['R']==.25):
            assert math.isclose(r['Z'],e0['Y0']/2,rel_tol=1e-12) if not rows else r['Z']>0
            assert math.isclose(r['D'],r['D_magnitude']+r['D_direction']+r['D_unresolved'],rel_tol=1e-10)
            rows.append(dict(t=r['t'],Z=r['Z'],B=r['Bnear']+r['Bfar'],D=r['D']/nu,E=e0['E0'],
                             direction_fraction=r['D_direction']/r['D'],magnitude_fraction=r['D_magnitude']/r['D'],
                             unresolved_fraction=r['D_unresolved']/r['D'],tail=r['enstrophy_tail']))
        channels={}
        for R in (.25,.5):
            rr=[r for r in src if r['R']==R]
            rr2=[]
            keys=('Bnear_prime_full_frozen','Bnear_prime_projected','Bnear_prime_full_pressure',
                  'Bnear_prime_full_viscous','Bnear_prime_full_deformation','Bnear_prime_full_filter_commutator','Dprime')
            for l,r in zip(rr,rr[1:]):
                q0,q1=l['H'],r['H']
                if max(q0,q1)<=0:continue
                a=-q0/(q1-q0) if q0<0 else 0.;b=-q0/(q1-q0) if q1<0 else 1.
                dt=(b-a)*(r['t']-l['t'])
                rr2.append({k:dt*(l[k]+(a+b)/2*(r[k]-l[k])) for k in keys})
            channels[str(R)]={k:math.fsum(r[k] for r in rr2) for k in keys}
        return rows,nu,dict(E='confirmed canonical E0 upper bound (instantaneous E unsupported)',source_hash=d['source_hash'],
               near_signed_physical_integrals=channels,pressure_scope='full frozen near/high-pass only, not global',
               gradient_budget=d['gradient_budget'],n=d['N'])
    d=json.loads(pick(z,'trace.json'));nu=d['nu'];meta=json.loads(pick(z,'geometry02_report.json'))
    for r in d['rows']:
        assert math.isclose(r['Gdot'],2*(r['I']-nu*r['P']),rel_tol=1e-8,abs_tol=1e-7)
        g=r['geometry'];support=g['f6_support_fraction'];direction=g['f6_geometry_integrated']/(nu*r['P'])
        rows.append(dict(t=r['t'],E=r['E'],Z=r['G']/2,B=r['I'],D=r['P'],
                         direction_fraction_lower=direction,direction_support=support,
                         magnitude_fraction_when_full=(1-direction if support==1. else None),
                         mask_projection_local_peak=g['peak_projection_rate'],tail=r['tailG_near_cut']))
    return rows,nu,dict(E='native instantaneous energy',n=d['n'],trace_status=d['status'],
                        source_hash=d['initial_sha256'],reported_max_tail=meta['max_tail'],
                        pressure_scope='not archived; local projection rate is not pressure or a global tangent')
def summarize(rows,nu):
    for r in rows:
        Z=r['Z'];p=r['D'];b=r['B']
        r['Ggeo']=max(b,0)**4/(Z*Z*p**3)
        r['CS_ratio']=p*r['E']/(2*Z**2)
        assert r['CS_ratio']>=1-1e-9
        for eta in (.5,.9):
            r['C_eta_'+str(eta)]=(b-eta*nu*p)/Z**1.75
    frontier=[];records=[];total=0.;peak=rows[0]['Z'];level=peak
    for a,b in zip(rows,rows[1:]):
        dt=b['t']-a['t'];assert dt>0
        def value(k,x):return a[k]+x*(b[k]-a[k])
        def dose(x,y):return dt*(y-x)*sum(w*value('Ggeo',t)*value('Z',t) for w,t in ((1,x),(4,(x+y)/2),(1,y)))/6
        total+=dose(0,1)
        if b['Z']>max(peak,a['Z']):
            f=max(0.,(peak-a['Z'])/(b['Z']-a['Z']))
            frontier.append(dose(f,1.))
        while a['Z']<2*level<=b['Z']:
            level*=2;x=(level-a['Z'])/(b['Z']-a['Z'])
            records.append(dict(t=value('t',x),Z=level,E=value('E',x),B=value('B',x),D=value('D',x),
                   cumulative_GZ=total-dose(x,1),cumulative_frontier_GZ=math.fsum(frontier)-dose(x,1)))
        peak=max(peak,b['Z'])
    peakG=max(rows,key=lambda r:r['Ggeo'])
    dos=dict(total_GZ=total,frontier_GZ=math.fsum(frontier),frontier_fraction=math.fsum(frontier)/total if total else None,
             record_hits=records,min_CS_ratio=min(r['CS_ratio'] for r in rows),n_samples=len(rows),T=rows[-1]['t'],
             max_tail=max(r['tail'] for r in rows),peak_Z=max(r['Z'] for r in rows),terminal_H=rows[-1]['B']-nu*rows[-1]['D'],
             peak_Ggeo=dict(t=peakG['t'],value=peakG['Ggeo'],at_terminal_sample=peakG is rows[-1]))
    for eta in (.5,.9):
        key='C_eta_'+str(eta);p=max(rows,key=lambda r:r[key])
        dos[key]=dict(maximum=p[key],t=p['t'],positive_samples=sum(r[key]>0 for r in rows),terminal=p[key] if p is rows[-1] else rows[-1][key])
    for key in ('direction_fraction','magnitude_fraction','unresolved_fraction','direction_fraction_lower','direction_support','magnitude_fraction_when_full'):
        vals=[r[key] for r in rows if r.get(key) is not None]
        if vals:dos[key]=dict(min=min(vals),max=max(vals),last=rows[-1][key],n=len(vals))
    return dos
def test():
    r=[dict(t=t,Z=1.,E=1.,B=3.,D=2.,tail=0.) for t in (0.,1.)]
    d=summarize(r,1.)
    assert d['min_CS_ratio']==1. and d['frontier_GZ']==0. and d['total_GZ']==81/8
def main():
    p=argparse.ArgumentParser();p.add_argument('--energy-meta',type=Path);p.add_argument('--out',type=Path);p.add_argument('--zip',action='append',default=[])
    a=p.parse_args();test()
    if not a.zip:return
    a.out.mkdir(parents=True,exist_ok=True);data={}
    e0=None
    if a.energy_meta:
        with archive(a.energy_meta.read_bytes(),'REF_E0') as z:e0=json.loads(pick(z,'checkpoint-audit.json'))['meta']
    for entry in a.zip:
        k,f=entry.split('=',1)
        with archive(Path(f).read_bytes(),k) as z:
            r,nu,m=load(z,k,e0);s=summarize(r,nu)
        data[k]=dict(nu=nu,artifact=IDS[k][0],sha256=IDS[k][1],**m,**s)
        with (a.out/(k+'.csv')).open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=r[0]);w.writeheader();w.writerows(r)
    (a.out/'summary.json').write_text(json.dumps(data,indent=2,allow_nan=False))
if __name__=='__main__':main()

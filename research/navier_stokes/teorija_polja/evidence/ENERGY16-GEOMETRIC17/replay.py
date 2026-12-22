"""Archive-only ENERGY16 / GEOMETRIC17. Supply downloaded authentic ZIPs as LABEL=ZIP."""
import argparse,csv,hashlib,io,json,math,zipfile
from pathlib import Path
TRAP=lambda t,x:math.fsum((b-a)*(p+q)/2 for a,b,p,q in zip(t,t[1:],x,x[1:]))
def pick(z,s):
    matches=[n for n in z.namelist() if n.endswith(s)]
    assert len(matches)==1,(s,matches)
    return z.read(matches[0])
def load(blob,kind,digest):
    assert hashlib.sha256(blob).hexdigest()==digest
    with zipfile.ZipFile(io.BytesIO(blob)) as z:
        assert z.testzip() is None
        if kind=='refine':
            m=json.loads(pick(z,'local-temporal.json'));nu=m['nu']
            for row in csv.DictReader(io.StringIO(pick(z,'local-temporal.csv').decode())):
                if float(row['R'])!=.25:continue
                t,Z,B,D=map(float,(row['t'],row['Z'],row['Bnear'],row['D']))
                B+=float(row['Bfar'])
                # These CSVs do not contain native E or total Bprime.
                yield dict(t=t,Z=Z,B=B,D=D,nu=nu,E=None,Bp=None,Dp=None,tail=float(row['enstrophy_tail']))
        else:
            from fractions import Fraction
            m=json.loads(pick(z,'spec.json'));nu=float(Fraction(m['nu']))
            for l in pick(z,'/stream.jsonl').splitlines():
                p=json.loads(l);Z=p['Z'];B=p['P'];D=p['D']
                assert abs((B-D)/(2*Z**2)-p['H'])<1e-10
                yield dict(t=p['t'],Z=Z,B=B,D=D,nu=nu,E=p['E'],Bp=p['Pdot'],Dp=p['Ddot'],
                           native_H=p['H'],tail=p.get('tail_enstrophy'),
                           raw_terms={k:p[k] for k in ('pressure','stretch2','visc_Pdot','Ddot_stretch','Ddot_transport','Ddot_visc','Pdot_residual') if k in p})
def analyze(rows):
    assert len(rows)>1 and all(b['t']>a['t'] for a,b in zip(rows,rows[1:]))
    t=[r['t'] for r in rows];Z=[r['Z'] for r in rows];nu=rows[0]['nu']
    def y(r,k):return r[k]*r['Z']
    def cross(a,b,f):
        if not a<b:return None
        return (f-a)/(b-a)
    for r in rows:
        z,b,d=r['Z'],r['B'],r['D'];p=d/nu
        r['Ppal']=p;r['Ggeo']=max(b,0)**4/(z*z*p**3) if z>0 and p>0 else 0
        r['Qraw']=(b-d)/z**2 if z>0 else 0.;r['Q']=max(r['Qraw'],0)
        yy=d/b if b>0 else 0.
        r['phase_y']=yy if b>0 else None
        r['phase_Phi']=yy**3*max(1-yy,0) if b>0 else 0.
        assert math.isclose(r['Q'],r['Ggeo']*r['phase_Phi']/nu**3,rel_tol=1e-10,abs_tol=1e-13)
        if b>0 and z>0 and d>0 and r['Bp'] is not None:
            r.update(logG_B=4*r['Bp']/b,logG_Z=-2*(b-d)/z,logG_P=-3*r['Dp']/d)
            r['logG_rate']=r['logG_B']+r['logG_Z']+r['logG_P']
            if 'raw_terms' in r:
                q=r['raw_terms']
                r['logG_existing_channels']={**{k:4*q[k]/b for k in ('pressure','stretch2','visc_Pdot') if k in q},**{k:-3*q[k]/d for k in ('Ddot_stretch','Ddot_transport','Ddot_visc') if k in q}}
                r['logG_unassigned']=r['logG_rate']-r['logG_Z']-sum(r['logG_existing_channels'].values())
    def stock(a,b,x,key):
        p,q=a[key],b[key]
        return p+(q-p)*x if p is not None and q is not None else None
    clocks=[0.]
    for a,b in zip(rows,rows[1:]):clocks.append(clocks[-1]+(b['t']-a['t'])*(a['Z']+b['Z'])/2)
    rec=[];level=Z[0];prev=(t[0],rows[0]['E'],0.,Z[0]);route=[];J=0.
    for i,(a,b) in enumerate(zip(rows,rows[1:])):
        p,q=a['Qraw'],b['Qraw'];dt=b['t']-a['t']
        if max(p,q)>0:
            lo=-p/(q-p) if p<0 else 0;hi=-p/(q-p) if q<0 else 1
            J+=dt*(hi-lo)*sum(w*(p+(q-p)*x)**2*stock(a,b,x,'Z') for w,x in ((1,lo),(4,(lo+hi)/2),(1,hi)))/6
        if b['Z']>max(level,a['Z']):
            x=max(0,(level-a['Z'])/(b['Z']-a['Z']))
            route.append(dict(t0=a['t']+dt*x,t1=b['t'],z0=max(level,a['Z']),z1=b['Z']))
        while b['Z']>=2*prev[3]>a['Z']:
            threshold=2*prev[3];x=cross(a['Z'],b['Z'],threshold)
            clk=clocks[i]+dt*x*(a['Z']+threshold)/2;e=stock(a,b,x,'E')
            loss=prev[1]-e if prev[1] is not None and e is not None else None
            model=2*nu*(clk-prev[2]); rec.append(dict(t=a['t']+x*dt,Z=threshold,deltaE_observed=loss,deltaE_clock=model,
                  energy_clock_residual=loss-model if loss is not None else None,K_block_log_slope=math.log(2)/(clk-prev[2])))
            prev=(a['t']+x*dt,e,clk,threshold)
        level=max(level,b['Z'])
    rr={k:max(rows,key=lambda x:x[k]) for k in ('Ggeo','B','Z','D')}
    ga=max(range(len(rows)),key=lambda i:rows[i]['Ggeo']);ba=max(range(len(rows)),key=lambda i:rows[i]['B'])
    span=rows[ga:ba+1]; logspan=None
    if span and all(r['B']>0 and r['Z']>0 and r['Ppal']>0 for r in span):
        a,b=span[0],span[-1]
        terms={k:f*math.log(b[k]/a[k]) for k,f in (('B',4),('Z',-2),('Ppal',-3))}
        logspan=dict(t_G=a['t'],t_B=b['t'],B_peak_boundary=ba==len(rows)-1,terms=terms,total=sum(terms.values()))
    return dict(log_endpoint_accounting=logspan,samples=len(rows),T=t[-1],peaks={k:dict(t=r['t'],value=r[k],right_boundary=r is rows[-1]) for k,r in rr.items()},
      Jplus=J,dose_G=TRAP(t,[y(r,'Ggeo') for r in rows]),dose_G2=TRAP(t,[r['Z']*r['Ggeo']**2 for r in rows]),
      active_right_censored=rows[-1]['Qraw']>0,tail_max=max(r['tail'] for r in rows if r['tail'] is not None),
      energy_error=(rows[0]['E']-rows[-1]['E']-2*nu*clocks[-1]) if rows[0]['E'] is not None else None,
      enstrophy_error=Z[-1]-Z[0]-TRAP(t,[r['B']-r['D'] for r in rows]),
      record_count=len(rec),records=rec,frontier_windows=len(route),
      K_frontier_clock_max=max(((x['z1']-x['z0'])/(x['t1']-x['t0'])/(.5*(x['z1']+x['z0']))**2 for x in route if x['t1']>x['t0']),default=0.))
def selftest():
    a=[dict(t=t,Z=1.,B=2.,D=2.,nu=1.,E=4.-2*t,Bp=0.,Dp=0.,tail=.1) for t in (0.,1.)]
    x=analyze(a);assert x['energy_error']==0 and x['Jplus']==0 and x['dose_G']==2 and x['dose_G2']==4
def main():
    p=argparse.ArgumentParser();p.add_argument('--manifest',type=Path);p.add_argument('--out',type=Path);p.add_argument('--zip',action='append',default=[])
    a=p.parse_args();selftest()
    if not a.zip:return
    m=json.loads(a.manifest.read_text());a.out.mkdir(parents=True,exist_ok=True)
    allout={}; series={}
    for item in a.zip:
        label,path=item.split('=',1);w=m[label];rows=list(load(Path(path).read_bytes(),w['kind'],w['sha256']))
        allout[label]=dict(**analyze(rows),source=w)
        with (a.out/(label+'.csv')).open('w',newline='') as f:
            names=sorted({k for r in rows for k in r if k not in ('raw_terms','logG_existing_channels')}|{k for r in rows for k in r.get('logG_existing_channels',{})})
            out=csv.DictWriter(f,fieldnames=names);out.writeheader()
            for r in rows:out.writerow({k:r.get(k,r.get('logG_existing_channels',{}).get(k)) for k in names})
        series[label]=rows
    from html import escape
    cols=['#0065bd','#a03622','#168449','#6339ab','#8f6700','#98765a','#106663','#bb2577','#534893']
    svg=['<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="650" viewBox="0 0 1000 650">','<rect width="1000" height="650" fill="white"/>']
    for group,key in enumerate(('Ggeo','Q')):
        y=40+300*group
        ymax=max(r[key] for a in series.values() for r in a) or 1
        tmax=max(a[-1]['t'] for a in series.values())
        svg.append(f'<path d="M75 {y}v230h700" fill="none" stroke="#333"/>')
        svg.append(f'<text x="75" y="{y-10}">{key} (0…{ymax:.5g})</text><text x="730" y="{y+247}">t≤{tmax:.4g}</text>')
        for i,(tag,data) in enumerate(series.items()):
            color=cols[i%len(cols)]
            pts=' '.join(f"{75+700*r['t']/tmax:.2f},{y+230-230*r[key]/ymax:.2f}" for r in data)
            svg.append(f'<polyline points="{pts}" fill="none" stroke="{color}" stroke-width="1.25"/>')
            svg.append(f'<text x="790" y="{y+20+18*i}" fill="{color}">{escape(tag)}</text>')
    (a.out/'geometric17.svg').write_text(''.join(svg)+'</svg>')
    (a.out/'energy16-geometric17.json').write_text(json.dumps(allout,indent=2,allow_nan=False))
if __name__=='__main__':main()

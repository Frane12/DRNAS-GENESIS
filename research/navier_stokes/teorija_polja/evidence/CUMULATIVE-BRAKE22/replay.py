"""CUMULATIVE-BRAKE22 archive-only Riccati/frontier replay."""
import argparse,csv,hashlib,io,json,math,zipfile
from pathlib import Path
KEYS=('A','A_NL','A_viscous','A_residual','A_pressure','A_deform','A_transport')
ALPHAS=(1.5,2.)
def row(r,nu):
    z=r['Z'];b=r['P'];d=r['D'];p=d/nu
    assert min(z,p)>0
    F=(b-d)/z**2;A=(r['Pdot']-r['Ddot'])/z**3
    assert math.isclose(F,2*r['H'],abs_tol=1e-10) and math.isclose(A,2*r['G'],abs_tol=1e-10)
    norm=z**3
    nl=2*sum(r[k] for k in ('U_stretch','U_deform','U_transport','U_pressure'))-(r['Ddot_stretch']+r['Ddot_transport'])/norm
    v=2*r['U_visc']-r['Ddot_visc']/norm
    y=d/b if b>0 else 0.
    G=max(b,0)**4/(z*z*p**3);phi=y**3*max(1-y,0)
    assert math.isclose(max(F,0),G*phi/nu**3,abs_tol=1e-12,rel_tol=1e-10)
    return dict(t=r['t'],Z=z,F=F,A=A,A_NL=nl,A_viscous=v,A_residual=A-nl-v,
                A_pressure=2*r['U_pressure'],A_deform=2*r['U_deform'],
                A_transport=2*r['U_transport']-r['Ddot_transport']/norm,Ggeo=G,phase_phi=phi,
                tail=r['tail_enstrophy'],B=b, Gprime=4*max(b,0)**3*r['Pdot']/(z*z*p**3)-2*G*(b-d)/z-3*G*r['Ddot']/d)
def load(b,s):
    assert hashlib.sha256(b).hexdigest()==s['sha256']
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert z.testzip() is None
        from fractions import Fraction
        def file(p):
            x=[k for k in z.namelist() if k.endswith(p)];assert len(x)==1
            return z.read(x[0])
        spec=json.loads(file('dns/spec.json'));nu=float(Fraction(spec['nu']))
        return [row(json.loads(x),nu) for x in file('dns/stream.jsonl').splitlines()],spec
def split_roots(f0,f1,a0,a1,alpha,l,h):
    df=f1-f0;da=a1-a0
    if alpha*df==0:mid=[]
    else:
        z=(da-2*alpha*f0*df)/(2*alpha*df*df)
        mid=[z] if l<z<h else []
    cuts=[l,*mid,h];roots=[]
    f=lambda x:a0+da*x-alpha*(f0+df*x)**2
    for p,q in zip(cuts,cuts[1:]):
        if f(p)*f(q)<0:
            lo,hi=p,q;sg=f(p)>0
            for _ in range(52):
                m=(lo+hi)/2
                if (f(m)>0)==sg:lo=m
                else:hi=m
            roots.append((lo+hi)/2)
    return sorted(set(cuts+roots))
def segment(p,q,l,h):
    dt=q['t']-p['t'];get=lambda k,x:p[k]+x*(q[k]-p[k])
    def integrate(fun,l,h):
        return dt*(h-l)*(fun(l)*get('Z',l)+4*fun((l+h)/2)*get('Z',(l+h)/2)+fun(h)*get('Z',h))/6
    od={k:integrate(lambda x:get(k,x),l,h) for k in (*KEYS,'Ggeo')}
    od['clock']=integrate(lambda x:1.,l,h)
    od['Jplus']=integrate(lambda x:get('F',x)**2,l,h)
    od['F0']=get('F',l);od['F1']=get('F',h);od['t0']=get('t',l);od['t1']=get('t',h)
    od['phase_phi_max']=max(get('phase_phi',l),get('phase_phi',h))
    for alpha in ALPHAS:
        fn=lambda x:get('A',x)-alpha*get('F',x)**2
        knots=split_roots(p['F'],q['F'],p['A'],q['A'],alpha,l,h)
        od['positive_residual_'+str(alpha)]=math.fsum(integrate(fn,u,v) for u,v in zip(knots,knots[1:]) if fn((u+v)/2)>0)
        od['peak_residual_'+str(alpha)]=max(fn(x) for x in knots)
        if alpha==2.:
            od['Fprime_pieces']=[integrate(fn,u,v) for u,v in zip(knots,knots[1:])]
    alpha=2.;f=lambda x:get('A',x)-alpha*get('F',x)**2-get('F',x)
    knots=split_roots(p['F'],q['F'],p['A']-p['F'],q['A']-q['F'],alpha,l,h)
    od['positive_linear_affine_residual']=math.fsum(integrate(f,u,v) for u,v in zip(knots,knots[1:]) if f((u+v)/2)>0)
    od['peak_linear_affine_residual']=max(f(x) for x in knots)
    return od
def aggregate(seg):
    keys=(*KEYS,'clock','Ggeo','Jplus','positive_residual_1.5','positive_residual_2.0','positive_linear_affine_residual')
    j={k:math.fsum(r[k] for r in seg) for k in keys}
    low=cur=exc=0.
    for r in seg:
        for x in r['Fprime_pieces']:
            cur+=x;low=min(low,cur);exc=max(exc,cur-low)
    endpoint=math.fsum(r['F1']-r['F0'] for r in seg)
    j.update(partial_net=cur,positive_excursion=exc,endpoint_F_increment=endpoint,
             identity_residual=endpoint-j['A']+2*j['Jplus'],
             max_affine_required_C_1_5=max((r['peak_residual_1.5'] for r in seg),default=None),
             max_sampled_linear_C=max((r['peak_linear_affine_residual'] for r in seg),default=None),
             max_phase_phi=max((r['phase_phi_max'] for r in seg),default=None))
    return j
def study(rows):
    assert len(rows)>=2 and all(b['t']>a['t'] for a,b in zip(rows,rows[1:]))
    active=[];front=[];gap=[];inactive=[];wave=[];cur=None;rmax=rows[0]['Z']
    for p,q in zip(rows,rows[1:]):
        f,g=p['F'],q['F']
        if max(f,g)>0:
            l=-f/(g-f) if f<0 else 0.;h=-f/(g-f) if g<0 else 1.
            x=segment(p,q,l,h);active.append(x)
            if cur is None or f<=0:cur=[];wave.append(cur)
            cur.append(x)
            if q['Z']>max(rmax,p['Z']):
                u=max(l,(rmax-p['Z'])/(q['Z']-p['Z']))
                if h>u:
                    front.append(segment(p,q,u,h))
                    if u>l:gap.append(segment(p,q,l,u))
                else:gap.append(x)
            else:gap.append(x)
        else:cur=None
        if min(f,g)<0:
            lo=f/(f-g) if f>0 else 0.;hi=f/(f-g) if g>0 else 1.
            points={lo,hi};v,w=p['Gprime'],q['Gprime']
            if v*w<0:
                cut=-v/(w-v)
                if lo<cut<hi:points.add(cut)
            pos_geo=math.fsum((q['t']-p['t'])*(b-a)*max(0,(2*v+(w-v)*(a+b))/2) for a,b in zip(sorted(points),sorted(points)[1:]))
            inactive.append((segment(p,q,lo,hi),pos_geo))
        rmax=max(rmax,q['Z'])
    out=[]
    for a in wave:
        q=aggregate(a);q.update(t0=a[0]['t0'],t1=a[-1]['t1'],
          right_censored=math.isclose(a[-1]['t1'],rows[-1]['t'],abs_tol=1e-13) and rows[-1]['F']>0)
        out.append(q)
    return dict(T=rows[-1]['t'],n=len(rows),max_tail=max(p['tail'] for p in rows),
                max_sampled_F=max(p['F'] for p in rows),terminal_F=rows[-1]['F'],max_sampled_G=max(p['Ggeo'] for p in rows),
                inactive_positive_Ftau=math.fsum(x['positive_residual_2.0'] for x,_ in inactive),
                inactive_positive_Gdot=math.fsum(v for _,v in inactive),
                active=aggregate(active),frontier=aggregate(front),below_record_active=aggregate(gap),waves=out),active,front
def test():
    # Constant F=1,Z=1,A=2 on interval: exact identity, F'=0.
    a=dict(t=0.,F=1.,Z=1.,A=2.,A_NL=2.,A_viscous=0.,A_residual=0.,A_pressure=0.,A_deform=0.,A_transport=0.,Ggeo=1.,phase_phi=.01,tail=0.,Gprime=0.)
    d,_,_=study([a,dict(a,t=1.)]); assert d['active']['identity_residual']==0. and d['active']['Jplus']==1.
    assert d['active']['positive_residual_1.5']==.5 and d['active']['positive_excursion']==0.
    assert d['frontier']['clock']==0.
    # An interior positive hump with zero crossings in A−2F².
    v=split_roots(0.,2.,-1.,7.,2.,0.,1.);assert len(v)==5
def main():
    p=argparse.ArgumentParser();p.add_argument('--manifest',type=Path);p.add_argument('--out',type=Path);p.add_argument('--zip',action='append',default=[])
    a=p.parse_args();test()
    if not a.zip:return
    m=json.loads(a.manifest.read_text());a.out.mkdir(parents=True,exist_ok=True)
    data={}
    for spec in a.zip:
        k,path=spec.split('=',1);rows,s=load(Path(path).read_bytes(),m[k]);stride=m[k].get('stride',1)
        full,_,_=study(rows);common,active,front=study(rows[::stride])
        data[k]=dict(native=full,common=common,spec=s,source=m[k])
        for sub,arr in [('active',active),('frontier',front)]:
            if not arr:continue
            with (a.out/(k+'-'+sub+'.csv')).open('w',newline='') as f:
                ks=[key for key in arr[0] if key!='Fprime_pieces'];writer=csv.DictWriter(f,fieldnames=ks);writer.writeheader()
                for r in arr:writer.writerow({key:r[key] for key in ks})
    (a.out/'summary.json').write_text(json.dumps(data,indent=2,allow_nan=False))
if __name__=='__main__':main()

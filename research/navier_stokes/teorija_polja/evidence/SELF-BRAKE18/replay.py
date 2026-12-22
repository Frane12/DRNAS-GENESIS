"""SELF-BRAKE18: signed archived G′; no DNS, no finite-difference derivative."""
import argparse,csv,hashlib,io,json,math,zipfile
from pathlib import Path
from fractions import Fraction

def budget(p,nu):
    z,b,d=p['Z'],p['P'],p['D']; pal=d/nu
    assert z>0 and d>0 and abs((b-d)/(2*z*z)-p['H'])<1e-10
    bp,dp=p['Pdot'],p['Ddot'];den=2*z**3
    gu=max(b,0)**4/(z*z*pal**3)
    wb=4*max(b,0)**3/(z*z*pal**3);wz=-2*gu/z;wd=-3*gu/d
    keys=('U_stretch','U_deform','U_transport','U_pressure','U_visc')
    br={k:p[k]*den for k in keys}
    bp_rem=bp-sum(br.values())
    draw={k:p[k] for k in ('Ddot_stretch','Ddot_transport','Ddot_visc')}
    dp_rem=dp-sum(draw.values())
    # Native U and Ddot are different derivative channels. Do not mix the
    # aggregate U with its detailed child terms, or add enstrophy sink twice.
    parts={k:wb*x for k,x in br.items()}
    parts.update({k:wd*x for k,x in draw.items()})
    parts.update(Bprime_projection_or_residual=wb*bp_rem,D_projection_or_residual=wd*dp_rem,
                 Z_production=wz*b,Z_viscous=-wz*d)
    visc=sum(parts[k] for k in ('U_visc','Ddot_visc','Z_viscous'))
    remainder=parts['Bprime_projection_or_residual']+parts['D_projection_or_residual']
    nl=sum(parts[k] for k in ('U_stretch','U_deform','U_transport','U_pressure','Ddot_stretch','Ddot_transport','Z_production'))
    exact=wb*bp+wz*(b-d)+wd*dp
    assert abs(exact-visc-nl-remainder)<=1e-10*(1+sum(abs(x) for x in parts.values()))
    native=(bp-dp)/den
    assert abs(native-p['G'])<1e-8*(1+abs(native))
    return dict(t=p['t'],Ggeo=gu,Gprime=exact,NL=nl,viscous=visc,residual=remainder,
                H=b-d,B=b,Z=z,Ppal=pal,tail=p['tail_enstrophy'],**parts)

def clipped(row,other,key,active,positive):
    """Integrate a linear sampled channel over sampled sign gates."""
    a,b=row[key],other[key]
    lo,hi=0.,1.
    pairs=[(row['H'],other['H'])] if active else []
    if positive: pairs.append((a,b))
    for p,q in pairs:
        if max(p,q)<=0:return 0.
        if p<0:lo=max(lo,-p/(q-p))
        if q<0:hi=min(hi,-p/(q-p))
    if hi<=lo:return 0.
    return (other['t']-row['t'])*(hi-lo)*(a+(b-a)*lo+a+(b-a)*hi)/2

def window(rows):
    assert len(rows)>1 and all(b['t']>a['t'] for a,b in zip(rows,rows[1:]))
    def calc(k,active,positive=False):
        return math.fsum(clipped(a,b,k,active,positive) for a,b in zip(rows,rows[1:]))
    keys=('Gprime','NL','viscous','residual','U_pressure','U_stretch','U_deform','U_transport','Ddot_transport')
    signed={k:calc(k,True) for k in keys}
    plus={k:calc(k,True,True) for k in ('Gprime','NL','viscous','residual')}
    return dict(T=rows[-1]['t'],n=len(rows),right_censored=rows[-1]['H']>0,max_tail=max(r['tail'] for r in rows),
                signed_active=signed,positive_active=plus,
                positive_viscous_nodes_active=sum(r['H']>0 and r['viscous']>0 for r in rows),
                negative_viscous_nodes_active=sum(r['H']>0 and r['viscous']<0 for r in rows),
                max_active_sampled_positive_excess=max((max(r['Gprime'],0.) for r in rows if r['H']>0),default=0),
                delta_G=rows[-1]['Ggeo']-rows[0]['Ggeo'],unmasked_integral_Gprime=calc('Gprime',False),
                unmasked_total_variation_positive=calc('Gprime',False,True))

def native(zipbytes,sha):
    assert hashlib.sha256(zipbytes).hexdigest()==sha
    with zipfile.ZipFile(io.BytesIO(zipbytes)) as z:
        assert z.testzip() is None
        def exact_suffix(s):
            hits=[q for q in z.namelist() if q.endswith(s)]
            assert len(hits)==1,hits
            return z.read(hits[0])
        nu=float(Fraction(json.loads(exact_suffix('spec.json'))['nu']))
        return [budget(json.loads(l),nu) for l in exact_suffix('/stream.jsonl').splitlines()]

def selftest():
    p=dict(t=0.,Z=1.,P=4.,D=3.,Ddot=0.,Pdot=2.,H=.5,G=1.,tail_enstrophy=0.,
           U_stretch=1.,U_deform=0.,U_transport=0.,U_pressure=0.,U_visc=0.,
           Ddot_stretch=0.,Ddot_transport=0.,Ddot_visc=0.)
    r=budget(p,1.);assert math.isclose(r['Gprime'],0.,abs_tol=1e-14)
    zero=budget(dict(p,P=0.,H=-1.5),1.);assert zero['Gprime']==0
    a=dict(t=0.,H=-1.,x=-1.);b=dict(t=1.,H=1.,x=1.);assert clipped(a,b,'x',True,True)==.25

def main():
    q=argparse.ArgumentParser();q.add_argument('--manifest',type=Path);q.add_argument('--out',type=Path);q.add_argument('--zip',action='append',default=[])
    a=q.parse_args();selftest()
    if not a.zip:return
    m=json.loads(a.manifest.read_text());a.out.mkdir(parents=True,exist_ok=True)
    full={}; allrows={}
    for spec in a.zip:
        label,path=spec.split('=',1); w=m[label]
        b=Path(path).read_bytes()
        if w['kind']=='refine':
            assert hashlib.sha256(b).hexdigest()==w['sha256']
            with zipfile.ZipFile(io.BytesIO(b)) as z:assert z.testzip() is None
            full[label]=dict(scope='endpoints only from GEOMETRIC17; global Bprime absent in REFINE archive')
            continue
        r=native(b,w['sha256']);full[label]=window(r);allrows[label]=r
        with (a.out/(label+'.csv')).open('w',newline='') as f:
            out=csv.DictWriter(f,fieldnames=r[0]);out.writeheader();out.writerows(r)
    for pair in (('wave_extreme64','wave_extreme96'),('tg48','tg64'),('random17_48','random17_64')):
        if all(k in allrows for k in pair):
            T=min(allrows[k][-1]['t'] for k in pair)
            full['matched_'+pair[0]]={k:window([r for r in allrows[k] if r['t']<=T+1e-12]) for k in pair}
    (a.out/'self-brake18-replay.json').write_text(json.dumps(full,indent=2,allow_nan=False))
if __name__=='__main__':main()

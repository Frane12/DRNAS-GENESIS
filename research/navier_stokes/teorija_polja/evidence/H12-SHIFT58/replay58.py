"""H12 paired rational archive replay, not PDE or donor certification."""
import json, hashlib, zipfile, sys
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'QUARTER-POOL56'))
from parent_audit import NU,H,CG,CP,CS,rt,transfer,k45
from check58 import residual_cap
ZIP='b902e8a54b1e07354154d0557fe97b6ed786d23ae161d77d51712b1cdb2d68c1'
RAW='96c7c7f76be2250b6b5991a1b43273cbf46fbe62b01c457782458b4298da05b6'
def sha(b):return hashlib.sha256(b).hexdigest()
p=Path(sys.argv[1]);assert sha(p.read_bytes())==ZIP
with zipfile.ZipFile(p) as z:
    assert z.testzip() is None and len(z.namelist())==1
    raw=z.read(z.namelist()[0]);assert sha(raw)==RAW
j=json.loads(raw);rows=j['rows'];trace=j['trace']
assert j['parts']==16 and F(j['h'])==H and j['budget']==6144 and len(rows)==66 and len(trace)==1053
assert rows[0]['start']=='1519b11ea71239940b371530d73e72601a846a18bf633481e99b7b9d30598198'
assert all(x['end']==y['start'] for x,y in zip(rows,rows[1:]))
scale=10**22
def up(q):return F(-(-q.numerator*scale//q.denominator),scale)
def rs(q):return up(rt(q))
def coeff(row):
    c=row['cell'];g=min(F(c['g']),F(c['phase']['rate']));ell=min(CG*F(c['g']),F(c['phase']['rate']))
    m=min(F(c['m']),F(row['lap']['rate']))
    return c,g,ell,m,F(c['r0']),F(c['r1']),F(c['H'])
def sign(row,k,A,B,ell):
    r=row['rates'];m1,m2,m3,m4=map(F,r['M'])
    return F(r['zmax'][k])+F(r['dual'])+ell*(min(rt(m1)*B,2*rt(m2)*A)+B*B)+2*NU*min(rt(m3)*B,rt(m4)*A)+max(0,k45(B))*B*B
def advance_bound(start,alpha,force,dt,square):
    theta=dt*alpha*(2 if square else 1)
    if abs(theta)>2:return None
    out=transfer(start,theta,dt*force*(2 if square else 1))
    return rs(out) if square else up(out)
def step(a,b,row,dt,absorb,old_R=None):
    c,g,ell,m,r0,r1,hc=coeff(row)
    ac=[]
    v=advance_bound(a,g-NU,r0,dt,False)
    if v is not None:ac.append(v)
    for L,v in c['dual']:
        t=advance_bound(a*a,g+NU*L,F(v),dt,True)
        if t is not None:ac.append(t)
    if not ac:return None
    an=min(ac);A=max(a,an)
    center=max(1,int((b/A)**2)) if A else 1
    Ls=sorted({0,1,max(1,center//2),center,center+1})
    eps=F(1,10**18);R=up(b+max(dt*r1,eps))
    for tries in range(20):
        if tries==12 and old_R is not None and old_R>b:R=old_R
        candidates=[]
        def add(alpha,force,method,t=F(0),pars=None,square=True):
            val=advance_bound(b*b if square else b,alpha,force,dt,square)
            if val is not None:candidates.append((val,method,t,pars))
        alpha=ell+k45(R)
        add(alpha,m*A*A+r1*R,'square')
        add(alpha,hc*A+r1,'norm',square=False)
        for cc,delta in ((CS,0),(CP,1)):
            for frac in (F(1,4),F(1,2),F(3,4),F(7,8)):
                mu=NU*frac;eta=NU-mu;y=3*cc*R/(4*mu)
                assert y>0 and eta>0
                for L in Ls:
                    al=ell+cc*R*y**3/4+mu*delta-2*eta*L
                    cap,t=residual_cap(r0,r1,A,R,F(L),eta) if absorb else (r1*R,F(0))
                    ff=(m+eta*L*L)*A*A+cap
                    add(al,ff,'shift' if t else 'tangent',t,dict(delta=delta,L=L,y=str(y),mu=str(mu),eta=str(eta),cap=str(cap),old_cap=str(r1*R)))
        if not candidates:return None
        bn,method,t,pars=min(candidates,key=lambda x:x[0]);B=max(b,bn)
        if B<R:return dict(a=an,b=bn,A=A,B=B,R=R,method=method,theta=t,parameters=pars)
        R=up(B+max(eps,(B-b)/100))
    return None
def run(absorb):
    a=b=F(0);count=neg=0;methods=Counter();out=[];events=[];failed=None;dt=H/16
    for cell,row in enumerate(rows):
        for k in range(16):
            i=cell*16+k
            old_R=F(trace[i]['R']) if i<len(trace) else None
            t=step(a,b,row,dt,absorb,old_R)
            if t is None:failed=[cell+1,k+1];break
            assert max(b,t['b'])==t['B']<t['R']
            a,b=t['a'],t['b'];ell=coeff(row)[2]
            hi=sign(row,k,t['A'],t['B'],ell)
            if neg==count and hi<0:neg+=1
            count+=1;methods[t['method']]+=1
            events.append(dict(cell=cell+1,k=k+1,hi=hi,**t))
        if failed:break
        out.append(dict(cell=cell+1,a=float(a),b=float(b)))
        print('SHIFT58_CELL',absorb,cell+1,float(b),str(F(neg,16)),flush=True)
    return dict(absorb=absorb,through=str(F(count,16)),signed=str(F(neg,16)),terminal_a=str(a),terminal_b=str(b),failed=failed,methods=dict(methods),cells=out,events=events)
baseline=run(False);new=run(True)
out=dict(scope='conditional archived scalar replay; no new DNS or residual/phase rederivation',zip_sha256=ZIP,raw_sha256=RAW,original_through=j['through'],original_signed=j['negative'],baseline=baseline,shift=new)
Path(__file__).with_name('replay58.json').write_text(json.dumps(out,default=str,indent=2)+'\n')
print('SHIFT58_RESULT',json.dumps({k:{a:b for a,b in v.items() if a not in ('cells','events')} for k,v in [('baseline',baseline),('shift',new)]},default=str),flush=True)

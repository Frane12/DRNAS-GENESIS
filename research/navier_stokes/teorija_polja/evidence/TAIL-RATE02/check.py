"""TAIL-RATE02: frozen periodic scalar replay, not a continuum certificate."""
import argparse,hashlib,json,math,zipfile
from pathlib import Path
from fractions import Fraction as F
from random import Random
from functools import lru_cache
from itertools import combinations
HASH={'tail-gap01-ci.zip':'8bc4c6cff6a5f34699aea204eeb4aac38e20f30591aa464b8d5be5a0f38b42ed','birth-72coarse.zip':'b7667965e243def9831132dfc80a56c35756d196d6ff62a07c0f4d4048c63c60','birth-72fine.zip':'c3656e933ea8c1a4ad3210f8b6f7538b53341065364987ee7f13522b202b0fa9','birth-96.zip':'a3588d2ccf46495740ac8ef708bd672106a3f8515419ffe1dd451d71712ae6c0'}
def exact():
    rng=Random(2026121500); count=0
    for _ in range(3000):
        z=F(rng.randrange(0,100),rng.randrange(1,100))
        p=5-9*z**4+4*z**9
        assert p==(z-1)**2*(4*z**7+8*z**6+12*z**5+16*z**4+20*z**3+15*z**2+10*z+5)>=0; count+=1
        p=3+4*z**7-7*z**4
        assert p==(z-1)**2*(4*z**5+8*z**4+12*z**3+9*z**2+6*z+3)>=0; count+=1
        t=A=W=F(0)
        for _ in range(8):
            h=F(rng.randrange(1,30),rng.randrange(1,30)); y=F(rng.randrange(0,30),rng.randrange(1,30))
            A+=h*y*y; W+=y*(t*h+h*h/2); t+=h
        assert W*W<=t**3*A/3; count+=1
    return count
@lru_cache(None)
def lattice(K):
    q=[i*i+j*j+k*k for i in range(-K+1,K) for j in range(-K+1,K) for k in range(-K+1,K) if 0<i*i+j*j+k*k<K*K]
    return len(q),sum(q)
def audit(tag,nu,rows):
    count=positive=0; ratio1=ratio2=0.; worst=0.; energy_defect=0.
    for a,b in combinations(rows,2):
        t=b['t']-a['t']; assert t>0
        E=a['E']; A=(E-b['E'])/nu; energy_defect=max(energy_defect,-A); assert A>=-1e-10; A=max(A,0.)
        for K,Fa in a['tails'].items():
            Fb=b['tails'][K]; n,S=lattice(K)
            bound1=2*math.sqrt(2*S)*E**1.5*t
            bound2=A/(2*K*K*t)+2*math.sqrt(n)*E*math.sqrt(t*A/3)
            gain=max(0.,Fb-Fa); positive+=gain>1e-12
            worst=max(worst,Fb-Fa-bound1,Fb-bound2)
            assert Fb-Fa<=bound1+1e-10 and Fb<=bound2+1e-10,(tag,K,a['t'],b['t'])
            if bound1:ratio1=max(ratio1,gain/bound1)
            if bound2:ratio2=max(ratio2,Fb/bound2)
            count+=1
    return dict(tag=tag,knots=len(rows),checks=count,positive_gain=positive,max_gain_over_bound=ratio1,max_tail_over_average_bound=ratio2,max_violation=worst,max_negative_energy_drop=energy_defect)
def main():
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    count=exact(); panels=[]
    for name,h in HASH.items():
        path=a.root/name;assert hashlib.sha256(path.read_bytes()).hexdigest()==h
        with zipfile.ZipFile(path) as z:
            assert z.testzip() is None; files=[n for n in z.namelist() if n.endswith('.json')];assert len(files)==1;d=json.loads(z.read(files[0]))
        if name.startswith('tail'):
            for tag in sorted({f['tag'] for f in d['fields']}):
                f=sorted((f for f in d['fields'] if f['tag']==tag),key=lambda f:f['t'])
                rows=[dict(t=r['t'],E=r['E'],tails={v['K']:v['F'] for v in r['rows']}) for r in f]
                panels.append(audit(tag,f[0]['nu'],rows))
        else:
            rows=[dict(t=r['t'],E=r['energy'],tails={int(K)//2:v['B'] for K,v in r['raw'].items()}) for r in d['rows']]
            panels.append(audit(name,.01,rows))
    C=2/(math.pi*math.sqrt(5)); C1=math.sqrt(2/3)/math.pi
    c=(10/9)*(4/9)**(.8)*C**(-.8); d=(7/3)*2**(-3/7)*(3*C1/(4*math.sqrt(3)))**(4/7)
    out=dict(exact_checks=count,archives=len(HASH),panels=panels,checks=sum(r['checks'] for r in panels),positive_gain=sum(r['positive_gain'] for r in panels),max_gain_over_bound=max(r['max_gain_over_bound'] for r in panels),max_tail_over_average_bound=max(r['max_tail_over_average_bound'] for r in panels),max_violation=max(r['max_violation'] for r in panels),constants=dict(C=C,C1=C1,pointwise=c,integrated_pointwise=5*c,averaged=d**(-7/5)),scope='T3 sampled finite intervals; energy difference proxy for exact dissipation; no integration or continuum certificate',global_R3='OPEN')
    a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print('TAIL_RATE02_FINAL',json.dumps(out,allow_nan=False))
if __name__=='__main__':main()

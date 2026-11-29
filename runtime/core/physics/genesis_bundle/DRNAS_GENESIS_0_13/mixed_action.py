"""GENESIS 0.11: mixed D-power grammar and exact proof-tactic portfolio."""
import argparse,hashlib,itertools,json,time
from pathlib import Path
from fractions import Fraction as Q
from math import comb
import numpy as np
import sympy as sp
from repair_search import eta,HX,HY,HZ,HS,direction_blocks
from extend_action import poly,der
ROOT=Path(__file__).resolve().parent
s=sp.Symbol('s');r=Q(1,2)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def coeff(p):
    p=sp.Poly(p,s);return [Q(str(p.nth(i))) for i in range(p.degree()+1)] if not p.is_zero else [Q(0)]
def shape(B,b,tactic):
    E=(3*B*B+6*s*s-6*s*r+r*r)/4
    m=(B*B-s*s)/4 if tactic=='conditional' else B*B/4
    return [Q(0),Q(0)]+[v/Q((i+1)*(i+2)) for i,v in enumerate(coeff(2*(E+b*(2*m*E+m*m))))]
def cuts(B,n):return sorted(set([-B+2*B*i/n for i in range(n+1)]+[r]))
def losses(P,T,h,d,M,C1,C2,b):
    common=-2*C1+4*d*h
    space=common+4*P*C2+(P+2*T)*h*h+8*P*(P+2*T)*h+8*T*P*P
    temporal=common+16*T*P*h+2*T*P*P
    extra=4*h*d*d
    space+=b*(extra+2*h*h*d*M+8*d*d*P+16*h*d*P*(P+2*T)+2*h*h*P*(P+2*T)**2)
    temporal+=b*(extra+4*h*h*d*P+32*h*d*P*T)
    return space,temporal

def interval_bound(B,b,tactic,c,n):
    E=lambda x:(3*B*B+6*x*x-6*x*r+r*r)/4
    H=Q(0);checks=0;pts=cuts(B,n)
    for l,u in zip(pts,pts[1:]):
        P=(B-l)/2;T=(B+u)/2;h=max(abs(l-r),abs(u-r));d=max(P*P/4,P*T);M=max(3*P,P+2*T)
        m=B*B/4 if tactic=='global' or l<=0<=u else (B*B-min(l*l,u*u))/4
        e=max(E(l),E(u));c2=2*(e+b*(2*m*e+m*m));c1=poly(der(c),l)
        H=max(H,*losses(P,T,h,d,M,c1,c2,b));checks+=2
    return H,checks

def bernmax(c,l,u):
    n=len(c)-1;w=u-l
    power=[sum(c[k]*comb(k,j)*l**(k-j)*w**j for k in range(j,n+1)) for j in range(n+1)]
    return max(sum(power[j]*Q(comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1))

def bernstein_bound(B,b,c,n):
    P=(B-s)/2;T=(B+s)/2;C1=poly(der(c),s);C2=poly(der(der(c)),s);H=Q(0);checks=0
    for sign in [-1,1]:
        h=sign*(s-r);pts=[v for v in cuts(B,n) if (v<=r if sign==-1 else v>=r)]
        ps=[]
        for d in [P*P/4,P*T]:
            for M in [3*P,P+2*T]:ps.extend(coeff(v) for v in losses(P,T,h,d,M,C1,C2,b))
        for p in ps:
            for l,u in zip(pts,pts[1:]):H=max(H,bernmax(p,l,u));checks+=1
    return H,checks

def symbolic():
    X,Y,Z,z,w,t,k,h,b=sp.symbols('X Y Z z w t k h b');D=X*Y-Z*Z
    V=(X+2*z*t)*Y-(Z+w*t)**2;L=k*(2*z*t)**2/2-(h+2*z*t)**2*V+b*(h+2*z*t)**2*V**2
    Q2=sp.Poly(L,t).nth(2);v=1-2*b*D;W=D+2*h*Y+4*Z**2
    sos=2*(k-2*(v*W+b*D**2))*z*z+v*(h*w+4*Z*z)**2+4*b*h*h*(Y*z-Z*w)**2
    assert sp.expand(Q2-sos)==0

def candidate(B,beta,nt,et,margin,t):
    b=beta/B**2;c=shape(B,b,nt)
    H,checks=interval_bound(B,b,nt,c,t['intervals']) if et=='interval' else bernstein_bound(B,b,c,t['bernstein_intervals'])
    assert H>0;a=min(Q(1),(1-margin)/H);co=[a*x for x in c];u=r/3;dip=a*u*(u-r)**2/(Q(1,2)+poly(der(co),u))
    return dict(B=str(B),root=str(r),beta=str(beta),b=str(b),null_tactic=nt,energy_tactic=et,a=str(a),coefficients=list(map(str,co)),loss=str(H),energy_lower=str(1-a*H),dip=str(dip),bound_checks=checks)

def hessian(bg,m):
    a=float(Q(m['a']));b=float(Q(m['b']));c=[float(Q(v)) for v in m['coefficients']];x,y=bg;X=x@eta@x;Y=y@eta@y;Z=x@eta@y;S=X+Y;D=X*Y-Z*Z;h=S-float(r)
    gx=np.r_[2*eta@x,np.zeros(4)];gy=np.r_[np.zeros(4),2*eta@y];gz=np.r_[eta@y,eta@x];gs=gx+gy;gd=Y*gx+X*gy-2*Z*gz;hd=Y*HX+X*HY-2*Z*HZ+np.outer(gx,gy)+np.outer(gy,gx)-2*np.outer(gz,gz)
    w=D-b*D*D;v=1-2*b*D
    return (.5+poly(der(c),S)-2*a*h*w)*HS+(poly(der(der(c)),S)-2*a*w)*np.outer(gs,gs)-a*h*h*v*hd-2*a*h*v*(np.outer(gs,gd)+np.outer(gd,gs))+2*a*b*h*h*np.outer(gd,gd)

def panel(models,t,deadline):
    rng=np.random.default_rng(t['seed']);base=rng.normal(size=(t['backgrounds'],8));base/=np.linalg.norm(base,axis=1)[:,None];base[1::2]*=rng.uniform(0,1,size=(len(base[1::2]),1))**(1/8);base=np.concatenate((base,[[0]*8,[1,0,0,0,0,0,0,0],[0,1,0,0,0,0,1,0],[.5,0,0,0,.5,0,0,0]]));dirs=rng.normal(size=(len(base),t['directions'],3));dirs/=np.linalg.norm(dirs,axis=2)[:,:,None];out={}
    for name,m in models.items():
        B=float(Q(m['B']));row=dict(backgrounds=0,directions=0,passed=0,min_energy=1e9,max_speed=0.,min_null=1e9);tm=[0,4];sc=[1,2,3,5,6,7]
        for i,bg in enumerate(base):
            if time.monotonic()>deadline:break
            H=hessian((bg*np.sqrt(B)).reshape(2,4),m);en=min(np.linalg.eigvalsh(H[np.ix_(tm,tm)])[0],np.linalg.eigvalsh(-H[np.ix_(sc,sc)])[0]);row['backgrounds']+=1;row['min_energy']=min(row['min_energy'],float(en))
            for n in dirs[i]:
                K,C,G=direction_blocks(H,n);nu=min(np.linalg.eigvalsh(K-C-G)[0],np.linalg.eigvalsh(K+C-G)[0]);row['min_null']=min(row['min_null'],float(nu));v=np.linalg.eigvals(np.block([[np.zeros((2,2)),np.eye(2)],[np.linalg.solve(K,G),np.linalg.solve(K,C)]]));speed=max(abs(v.real));row['directions']+=1;row['max_speed']=max(row['max_speed'],float(speed));row['passed']+=int(en>0 and max(abs(v.imag))<1e-9 and speed<=1+1e-9 and nu>=-1e-9)
        row['complete']=row['backgrounds']==len(base);out[name]=row
    return out

def run(t,seconds,budget):
    assert 1<=len(t['domains'])<=5 and all(1<=Q(B)<=3 for B in t['domains']);assert 1<=len(t['betas'])<=12 and Q(0) in map(Q,t['betas']) and any(Q(b)>0 for b in t['betas']) and all(0<=Q(b)<=1 for b in t['betas']);assert 0<Q(t['margin'])<1 and 4<=t['intervals']<=128 and 4<=t['bernstein_intervals']<=64 and 1<=t['backgrounds']<=512 and 1<=t['directions']<=12
    end=time.monotonic()+seconds;symbolic();out=dict(status='UNKNOWN',complete=False,enumerated=0,domains={});models={};old=json.loads((ROOT/'results_0_10.json').read_text())
    for B in map(Q,t['domains']):
        rows=[]
        for beta,nt,et in itertools.product(map(Q,t['betas']),['global','conditional'],['interval','bernstein']):
            if time.monotonic()>end or out['enumerated']>=budget:return out
            rows.append(candidate(B,beta,nt,et,Q(t['margin']),t));out['enumerated']+=1
        key=lambda m:(Q(m['dip']),-m['bound_checks']);best=max(rows,key=key);mix=max((m for m in rows if Q(m['b'])>0),key=key);fixed=max((m for m in rows if m['energy_tactic']=='interval'),key=key);base=dict(old['domains'][str(B)]['selected'],b='0');assert Q(base['energy_lower'])==Q(t['margin'])
        out['domains'][str(B)]=dict(candidates=rows,best=best,best_mixed=mix,best_interval=fixed,baseline=base,ratio=str(Q(best['dip'])/Q(base['dip_c2'])),mixed_ratio=str(Q(mix['dip'])/Q(base['dip_c2'])))
        models.update({str(B)+'/'+k:m for k,m in [('best',best),('mixed',mix),('old',base)]})
    out['panel']=panel(models,t,end);out['complete']=all(v['complete'] for v in out['panel'].values());out['status']='BOUNDED_MIXED_CERTIFICATES' if out['complete'] and all(v['passed']==v['directions'] for v in out['panel'].values()) else 'UNKNOWN_OR_PANEL_FAILURE';return out

def main():
    p=argparse.ArgumentParser();p.add_argument('task');p.add_argument('--seconds',type=float,default=100);p.add_argument('--budget',type=int,default=60);p.add_argument('--audit');a=p.parse_args();assert __debug__ and 0<a.seconds<=600 and 1<=a.budget<=10000
    if a.audit:
        import subprocess,sys
        return subprocess.call([sys.executable,str(ROOT/'audit_mixed.py'),a.task,a.audit])
    t=json.loads(Path(a.task).read_text());out=run(t,a.seconds,a.budget);out.update(task_sha256=sha(a.task),source_sha256=sha(__file__),baseline_sha256=sha(ROOT/'results_0_10.json'));print(json.dumps(out,indent=2));return 0
if __name__=='__main__':raise SystemExit(main())

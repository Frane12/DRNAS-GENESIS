"""GENESIS 0.10: rational interval certificate synthesis for multiple even reentry orders."""
from fractions import Fraction as Q
from pathlib import Path
import json,argparse,hashlib,time,math
import numpy as np
import sympy as sp
from repair_search import eta,HX,HY,HZ,HS,direction_blocks
ROOT=Path(__file__).resolve().parent

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def q(x):return Q(str(x))
def poly(c,s):return sum(v*s**i for i,v in enumerate(c))
def der(c):return [i*c[i] for i in range(1,len(c))]
def shape(B,r,p,mix):
    S=sp.Symbol('S');b,rr=sp.Rational(str(B)),sp.Rational(str(r));M=sp.Rational(str(mix))
    C=sp.Rational(p*(p+1),2);E=C*(b*b-S*S)/4+((p+1)*S-rr)**2/4
    env=(S-rr)**(p-2)*E;U=env.subs(S,-b)
    g=sp.Poly(sp.integrate(sp.integrate(2*(M*env+(1-M)*U),S),S),S)
    return [q(g.nth(i)) for i in range(g.degree()+1)]
def proof_identity(p):
    X,Y,Z,r,B,z,w,t,k=sp.symbols('X Y Z r B z w t k',real=True);S=X+Y;D=X*Y-Z*Z;h=S-r
    A=sp.Rational(p*(p-1),2);C=sp.Rational(p*(p+1),2);W=A*D+p*Y*h+p*p*Z**2
    E=C*(B*B-S*S)/4+((p+1)*S-r)**2/4;G=B*B-(X-Y)**2-4*Z*Z;opt=((p+1)*S-r)/(2*p)
    assert sp.expand(E-W-C*G/4-p*p*(Y-opt)**2)==0
    L=k*S*S-D*h**p;v=L.subs({X:X+2*z*t,Z:Z+w*t},simultaneous=True);second=sp.diff(v,t,2).subs(t,0)/2;M=sp.hessian(second,(z,w))/2
    assert sp.expand(M.det()-4*h**p*(k-h**(p-2)*W))==0
    assert sp.expand(M[1,1]-h**p)==0
    assert sp.expand(M[0,0]-4*(k-h**(p-2)*(W-p*p*Z*Z)))==0
    return True

def bound(B,r,p,mix,c,intervals):
    C=Q(p*(p+1),2);E=lambda s:C*(B*B-s*s)/4+((p+1)*s-r)**2/4
    U=(B+r)**(p-2)*E(-B);cp=der(c);cuts=sorted(set([-B+2*B*i/intervals for i in range(intervals+1)]+[r]));worst=Q(0);where=None
    for l,u in zip(cuts,cuts[1:]):
        P=(B-l)/2;T=(B+u)/2;h=max(abs(l-r),abs(u-r));D=max(P*P/4,T*P)
        F2=2*(mix*h**(p-2)*max(E(l),E(u))+(1-mix)*U)
        f0=h**p;f1=p*h**(p-1);f2=p*(p-1)*h**(p-2);common=-2*poly(cp,l)+2*D*f1
        spatial=common+4*P*F2+(P+2*T)*f0+4*P*(P+2*T)*f1+4*T*P*P*f2
        temporal=common+8*T*P*f1+T*P*P*f2
        for side,v in [('space',spatial),('time',temporal)]:
            if v>worst:worst=v;where=[str(l),str(u),side]
    return worst,where

def model(B,r,p,mix,c,H,where,margin,cap):
    a=min((1-margin)/H,cap);s=r/3;co=[a*v for v in c];fp=Q(1,2)+poly(der(co),s);dip=a*s*(s-r)**p/fp
    rp=Q(1,2)+poly(der(co),r);rpp=poly(der(der(co)),r)
    return dict(B=str(B),root=str(r),power=p,mix=str(mix),a=str(a),coefficients=list(map(str,co)),loss_per_a=str(H),worst_interval=where,energy_lower=str(1-a*H),dip_c2=str(dip),parallel_c2_reentry=str(rp/(rp+2*r*rpp)))

def hessian(bg,m):
    a=float(q(m['a']));r=float(q(m['root']));p=m['power'];c=[float(q(x)) for x in m['coefficients']];x,y=bg;X=x@eta@x;Y=y@eta@y;Z=x@eta@y;S=X+Y;D=X*Y-Z*Z
    gx=np.r_[2*eta@x,np.zeros(4)];gy=np.r_[np.zeros(4),2*eta@y];gz=np.r_[eta@y,eta@x];gs=gx+gy
    gd=Y*gx+X*gy-2*Z*gz;hd=Y*HX+X*HY-2*Z*HZ+np.outer(gx,gy)+np.outer(gy,gx)-2*np.outer(gz,gz)
    h=S-r;f=-a*h**p;fp=-a*p*h**(p-1);fpp=-a*p*(p-1)*h**(p-2)
    return (.5+poly(der(c),S)+D*fp)*HS+(poly(der(der(c)),S)+D*fpp)*np.outer(gs,gs)+f*hd+fp*(np.outer(gd,gs)+np.outer(gs,gd))

def numeric_panel(models,t,deadline):
    rng=np.random.default_rng(t['seed']);n=t['backgrounds'];d=t['directions'];base=rng.normal(size=(n,8));base/=np.linalg.norm(base,axis=1)[:,None];base*=rng.uniform(0,1,size=(n,1))**(1/8);base[::2]/=np.linalg.norm(base[::2],axis=1)[:,None]
    base=np.concatenate(([[0]*8,[1,0,0,0,0,0,0,0],[0,1,0,0,0,0,0,0],[0,0,0,0,0,0,1,0],[.5,0,0,0,.5,0,0,0]],base));dirs=rng.normal(size=(len(base),d,3));dirs/=np.linalg.norm(dirs,axis=2)[:,:,None];dirs[:,0]=[1,0,0]
    out={};tm=[0,4];spc=[1,2,3,5,6,7]
    for name,m in models.items():
        B=float(q(m['B']));row=dict(backgrounds=0,energy_passed=0,directions=0,causal_passed=0,min_energy=1e9,max_speed=0.,min_null=1e9);witness=None
        for i,bg in enumerate(base):
            if time.monotonic()>deadline:break
            H=hessian((bg*math.sqrt(B)).reshape(2,4),m);en=min(np.linalg.eigvalsh(H[np.ix_(tm,tm)])[0],np.linalg.eigvalsh(-H[np.ix_(spc,spc)])[0]);row['backgrounds']+=1;row['energy_passed']+=int(en>1e-9);row['min_energy']=min(row['min_energy'],float(en))
            for nv in dirs[i]:
                K,C,G=direction_blocks(H,nv);row['directions']+=1;null=min(np.linalg.eigvalsh(K-C-G)[0],np.linalg.eigvalsh(K+C-G)[0]);row['min_null']=min(row['min_null'],float(null))
                try:v=np.linalg.eigvals(np.block([[np.zeros((2,2)),np.eye(2)],[np.linalg.solve(K,G),np.linalg.solve(K,C)]]));speed=float(max(abs(v.real)));ok=en>1e-9 and max(abs(v.imag))<1e-9 and speed<=1+1e-9 and null>=-1e-9
                except np.linalg.LinAlgError:speed=0.;ok=False
                row['max_speed']=max(row['max_speed'],speed);row['causal_passed']+=int(ok)
                if not ok and witness is None:witness={'background':(bg*math.sqrt(B)).tolist(),'direction':nv.tolist(),'energy':float(en),'null_min':float(null),'speed':speed}
        row['complete']=row['backgrounds']==len(base);row['first_failure']=witness;out[name]=row
    return out

def validate(t):
    assert t['schema']==1 and t['reference']=='results_0_9.json';assert 0<len(t['domains'])<=8 and all(Q(1)<=q(B)<=4 for B in t['domains']);assert t['powers']==[2,4,6];assert 1<=t['mix_denominator']<=16 and 8<=t['intervals']<=256;assert 0<q(t['margin'])<1 and 0<q(t['scale_cap'])<=4;assert 1<=t['backgrounds']<=2048 and 1<=t['directions']<=16

def run(t,seconds,budget):
    validate(t);end=time.monotonic()+seconds;ref=json.loads((ROOT/t['reference']).read_text());r=q(ref['selected']['root']);assert 0<r<1;assert all(proof_identity(p) for p in t['powers']);out={'reference_sha256':sha(ROOT/t['reference']),'domains':{},'enumerated':0,'complete':False}
    mden=t['mix_denominator'];margin=q(t['margin']);cap=q(t['scale_cap'])
    for B in map(q,t['domains']):
        rows=[]
        for p in t['powers']:
            for j in range(mden+1):
                if out['enumerated']>=budget or time.monotonic()>end:out['status']='UNKNOWN';return out
                mix=Q(j,mden);c=shape(B,r,p,mix);H,w=bound(B,r,p,mix,c,t['intervals']);assert H>0
                rows.append(model(B,r,p,mix,c,H,w,margin,cap));out['enumerated']+=1
        key=lambda v:(q(v['dip_c2']),q(v['energy_lower']),-v['power'],-q(v['mix']))
        out['domains'][str(B)]={'selected':max(rows,key=key),'best_by_power':{str(p):max((v for v in rows if v['power']==p),key=key) for p in t['powers']},'candidates':rows}
    baseline=dict(ref['selected'],power=2);models={}
    for B,v in out['domains'].items():
        models['old_B'+B]=dict(baseline,B=B);models['new_B'+B]=v['selected'];v['dip_ratio_vs_0_9']=str(q(v['selected']['dip_c2'])/q(baseline['dip_c2_at_r_over_3']))
    out['panel']=numeric_panel(models,t,end);out['complete']=all(v['complete'] for v in out['panel'].values());out['status']='BOUNDED_INTERVAL_CERTIFICATE' if out['complete'] and all(v['directions']==v['causal_passed'] for k,v in out['panel'].items() if k.startswith('new')) else 'UNKNOWN_OR_PANEL_FAILURE';return out

def main():
    ap=argparse.ArgumentParser();ap.add_argument('task');ap.add_argument('--seconds',type=float,default=60);ap.add_argument('--budget',type=int,default=5000);ap.add_argument('--audit');a=ap.parse_args();assert 0<a.seconds<=600 and 1<=a.budget<=100000
    t=json.loads(Path(a.task).read_text());out=run(t,a.seconds,a.budget);out.update(task_sha256=sha(a.task),source_sha256=sha(__file__))
    if a.audit:
        ok=out==json.loads(Path(a.audit).read_text());print(json.dumps({'status':'VERIFIED_REPLAY' if ok else 'REJECTED_REPLAY'}));return 0 if ok else 1
    print(json.dumps(out,indent=2));return 0
if __name__=='__main__':raise SystemExit(main())

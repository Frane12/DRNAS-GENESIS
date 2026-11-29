"""GENESIS UNKNOWN pilot, exact double-return characteristic model.
Run with the 0.12 engines on PYTHONPATH. Bounded rational model search.
"""
import itertools,json,time
from fractions import Fraction as Q
import numpy as np
import sympy as sp
from proof_synthesis import mul,plus,scale,ev,affine,coefficients,tr
from sturm_control import run as sturm
from audit_sturm import verify as audit
from repair_search import eta,HX,HY,HZ,HS,direction_blocks

def der(p):return tr(i*p[i] for i in range(1,len(p)))
def integ(p):return tr([Q(0)]+[v/Q(i+1) for i,v in enumerate(p)])
def powp(p,k):
    r=(Q(1),)
    for _ in range(k):r=mul(r,p)
    return r
def rational_upper(p,n=4):
    h=max(abs(v) for i in range(n) for v in coefficients(affine(p,Q(-1)+Q(2*i,n),Q(-1)+Q(2*(i+1),n)),len(p)-1))
    return Q(h.numerator*1024//h.denominator+1,1024)
def candidate(r1,r2,k,t,u,margin=Q(1,4)):
    g=mul(mul((-r1,Q(1)),(-r2,Q(1))),powp((Q(1),Q(1)),k));gp=der(g);gpp=der(gp);w=powp(g,4)
    K=plus(plus(scale(powp(g,2),4*t+u/2),scale(powp(gp,2),11+4/t)),scale(powp(gpp,2),1/(2*u)))
    C2=mul(powp(g,2),K);C1=integ(C2);C=integ(C1)
    bounds=[rational_upper(p) for p in (w,der(w),der(der(w)),C1,C2)]
    b0,b1,b2,c1,c2=bounds;H=7*b0+Q(17,2)*b1+b2+2*c1+4*c2;a=(1-margin)/H
    probes=[r1/2,(r1+r2)/2,(r2+1)/2]
    dips=[a*s*ev(w,s)/(Q(1,2)+a*ev(C1,s)) for s in probes]
    return dict(roots=(r1,r2),k=k,t=t,u=u,g=g,w=w,K=K,C=C,C1=C1,C2=C2,bounds=bounds,H=H,a=a,probes=probes,dips=dips,score=min(dips),margin=margin)
def encode(o):
    if isinstance(o,Q):return str(o)
    if isinstance(o,dict):return {k:encode(v) for k,v in o.items()}
    if isinstance(o,(list,tuple)):return [encode(v) for v in o]
    return o

def symbolic():
    X,Y,Z,z,v,g,h,j,K=sp.symbols('X Y Z z v g h j K',real=True);D=X*Y-Z**2
    e=sp.Symbol('e');deltaD=2*(Y*z-Z*v)*e-v*v*e*e
    wt=g**4+8*g**3*h*z*e+2*(12*g*g*h*h+4*g**3*j)*z*z*e*e
    Q2=sp.expand(g*g*K*2*z*z*e*e-(D+deltaD)*wt).coeff(e,2)
    sos=(g*g*v+8*Z*g*h*z)**2+g*g*z*z*(2*K-16*Y*g*h-2*D*(12*h*h+4*g*j)-64*Z*Z*h*h)
    assert sp.expand(Q2-sos)==0
    return str(sp.factor(Q2-sos))

def hess(bg,m):
    x,y=bg;X=x@eta@x;Y=y@eta@y;Z=x@eta@y;S=X+Y;D=X*Y-Z*Z
    gx=np.r_[2*eta@x,np.zeros(4)];gy=np.r_[np.zeros(4),2*eta@y];gz=np.r_[eta@y,eta@x];gs=gx+gy;gd=Y*gx+X*gy-2*Z*gz
    hd=Y*HX+X*HY-2*Z*HZ+np.outer(gx,gy)+np.outer(gy,gx)-2*np.outer(gz,gz)
    val=lambda p:float(np.polynomial.polynomial.polyval(S,list(map(float,p))))
    a=float(m['a']);w=m['w'];wp=der(w);wpp=der(wp)
    return HS/2+a*(val(m['C1'])*HS+val(m['C2'])*np.outer(gs,gs)-val(w)*hd-D*val(wp)*HS-D*val(wpp)*np.outer(gs,gs)-val(wp)*(np.outer(gs,gd)+np.outer(gd,gs)))

def panel(m,seed=131327,count=512,directions=8):
    rng=np.random.default_rng(seed);base=rng.normal(size=(count,8));base/=np.linalg.norm(base,axis=1)[:,None];base[1::2]*=rng.uniform(0,1,size=(len(base[1::2]),1))**(1/8)
    controls=[]
    for r in m['roots']:
        for b in (0.,(1-float(r))/8,(1-float(r))/4):
            controls.append([np.sqrt(float(r)+b),0,0,0,0,np.sqrt(b),0,0])
    base=np.concatenate((base,controls));N=0;passed=0;mine=1e9;maxv=0.;nullmin=1e9;returnerr=0.
    for i,bg in enumerate(base):
        H=hess(bg.reshape(2,4),m);tm=[0,4];sc=[1,2,3,5,6,7];en=min(np.linalg.eigvalsh(H[np.ix_(tm,tm)])[0],np.linalg.eigvalsh(-H[np.ix_(sc,sc)])[0]);mine=min(mine,float(en))
        for n in rng.normal(size=(directions,3)):
            n=n/np.linalg.norm(n);K,C,G=direction_blocks(H,n);nu=min(np.linalg.eigvalsh(K-C-G)[0],np.linalg.eigvalsh(K+C-G)[0]);nullmin=min(nullmin,float(nu));v=np.linalg.eigvals(np.block([[np.zeros((2,2)),np.eye(2)],[np.linalg.solve(K,G),np.linalg.solve(K,C)]]));speed=max(abs(v.real));maxv=max(maxv,float(speed));passed+=int(en>0 and max(abs(v.imag))<1e-9 and speed<=1+1e-9 and nu>=-1e-9);N+=1
            if i>=count:returnerr=max(returnerr,float(max(abs(abs(v.real)-1))))
    return dict(backgrounds=len(base),directions=N,passed=passed,min_energy=mine,max_characteristic_speed=maxv,min_null=nullmin,return_controls=len(controls)*directions,max_return_error=returnerr)

def certificates(m):
    tasks=[]
    for p,b in zip((m['w'],der(m['w']),der(der(m['w'])),m['C1'],m['C2']),m['bounds']):
        for sign in (-1,1):
            task={'kind':'scalar','interval':['-1','1'],'p':list(map(str,plus((b,),scale(p,sign))))}
            cert=sturm(task,200,10);assert cert['status']=='PROVED' and audit(task,cert);tasks.append({'task':task,'certificate':cert})
    for r in m['roots']:
        assert all(ev(p,r)==0 for p in (m['w'],der(m['w']),der(der(m['w'])),m['C2']))
        assert Q(1,2)+m['a']*ev(m['C1'],r)>0
    return tasks

def main():
    start=time.monotonic();assert symbolic()=='0';rows=[]
    for r1,r2 in itertools.combinations([Q(i,8) for i in range(1,8)],2):
        if r2-r1<Q(1,4):continue
        for k,t,u in itertools.product((0,1),(Q(1),Q(4)),(Q(1),Q(4))):rows.append(candidate(r1,r2,k,t,u))
    m=max(rows,key=lambda v:v['score']);cert=certificates(m);p=panel(m)
    assert p['directions']==p['passed'];
    out=dict(status='BOUNDED_MODEL_CANDIDATE',enumerated=len(rows),selection_rule='maximize minimum of three squared-speed dips at interval midpoints',selected=m,candidates=[{k:r[k] for k in ('roots','k','t','u','score','a','dips')} for r in rows],certificates=cert,panel=p,symbolic_null_identity=True,elapsed_s=time.monotonic()-start)
    print(json.dumps(encode(out),indent=2))
if __name__=='__main__':main()

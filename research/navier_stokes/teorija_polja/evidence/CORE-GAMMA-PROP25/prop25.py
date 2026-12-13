"""Exact rational carry-over of TURN24 Galerkin error; full periodic L2 residual bound conditional on smooth existence."""
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent / "CORE-GAMMA-INTERVAL23"))
from interval23 import *
from math import lcm,comb
S=10**22

def up(x):return Q((x.numerator*S+x.denominator-1)//x.denominator,S)
def norm(a):
    x=inner(a,a);n=(x.numerator*S*S+x.denominator-1)//x.denominator
    t=isqrt(n);return Q(t+(t*t<n),S)
def integers(a):
    d=1
    for v in a.values():
        for x in v:d=lcm(d,x.denominator)
    return d,{k:tuple(int(x*d) for x in v) for k,v in a.items()}
def conv(a,b,region='inside'):
    da,aa=integers(a);db,bb=integers(b);out={}
    for p,v in aa.items():
        for q,w in bb.items():
            k=tuple(p[i]+q[i] for i in range(3))
            if k==(0,0,0) or ((k in MODES)!=(region=='inside')):continue
            c=dot(q,v)
            if not c:continue
            old=out.get(k,(0,0,0));out[k]=tuple(old[i]+c*w[i] for i in range(3))
    r={}
    for k,v in out.items():
        k2=dot(k,k);kv=dot(k,v);z=tuple(Q(k2*v[i]-kv*k[i],k2*da*db) for i in range(3))
        if any(z):r[k]=z
    return r
def jets(v,nu):
    f=add(conv(v,v),visc(v,nu));g=add(conv(f,v),conv(v,f),visc(f,nu));j=add(conv(g,v),scale(conv(f,f),2),conv(v,g),visc(g,nu))
    def ej(P):return [inner(v,v,P)/2,inner(v,f,P),inner(f,f,P)+inner(v,g,P),3*inner(f,g,P)+inner(v,j,P)]
    B,F=ej(V),ej(W);q=[F[0]/B[0]]
    for n in range(1,4):q.append((F[n]-sum(comb(n,i)*q[i]*B[n-i] for i in range(n)))/B[0])
    return f,g,j,q,B
def round_field(a):
    r={}
    for k,v in a.items():
        if k<tuple(-x for x in k):continue
        j=max(range(3),key=lambda j:abs(k[j]));w=[Q(round(x*S),S) for x in v];w[j]=-sum(k[i]*w[i] for i in range(3) if i!=j)/k[j]
        if any(w):r[k]=tuple(w);r[tuple(-x for x in k)]=tuple(-x for x in w)
    assert all(dot(k,v)==0 for k,v in r.items())
    return r
def initial24():
    source=HERE/'candidate.json'
    if not source.exists():source=HERE.parent/'CORE-GAMMA-TURN24'/'candidate.json'
    p=json.loads(source.read_text());u={}
    for k,v in p['pairs']:
        k=tuple(k);v=tuple(Q(x,8) for x in v);assert dot(k,v)==0
        u[k]=v;u[tuple(-x for x in k)]=tuple(-x for x in v)
    return u
def rate_err(v,q,B,f,e,U,nu):
    vc=norm(v); L=48*(U+vc)+12*nu; F=norm(f)+L*e
    db=(U+vc)*e/2;b=B[0]-db;assert b>0
    return (e*F+vc*L*e+(db/b)*U*F+abs(q[1])*db)/b
def q_err(v,e,U):
    db=(U+norm(v))*e/2;b=inner(v,v)/2-db
    return db/b if b>0 else None

def main():
    u=initial24();nu=Q(307194167423129,40651259904000000);h=Q(1,100000);U=norm(u);v=u;e=Q(0);ec=Q(0);rows=[];windows=[]
    for i in range(21):
        f,g,j,q,B=jets(v,nu)
        if i==0:assert f==jet(u,nu)[2]
        err=rate_err(v,q,B,f,e,U,nu)
        rows.append(dict(t=i*h,q=q[0],rate=q[1],rate_error=err,rate_lower=q[1]-err,rate_upper=q[1]+err,galerkin_error=e,full_periodic_L2_error=ec,full_q_error=q_err(v,ec,U)))
        if i==20:break
        vc=norm(v);L=96*vc+12*nu;assert h*L<1
        A1=norm(f)/(1-L*h);A2=L*A1;A3=L*A2+96*A1*A1;A4=L*A3+288*A1*A2
        local=h**4*A4/24
        Lip=48*(U+vc);assert Lip*h<1
        pred=add(v,scale(f,h),scale(g,h*h/2),scale(j,h**3/6));new=round_field(pred);jump=norm(add(new,scale(pred,-1)))
        en=up(e/(1-Lip*h)+local+jump)
        a1,a2,a3=norm(f),norm(g)/2,norm(j)/6
        dv=h*a1+h*h*a2+h**3*a3;P=vc+dv
        r3=48*(2*vc*a3+2*a1*a2)+12*nu*a3
        r4=48*(2*a1*a3+a2*a2);r5=96*a2*a3;r6=48*a3*a3
        rin=h**3*r3+h**4*r4+h**5*r5+h**6*r6
        outside=norm(conv(v,v,'outside'));rout=outside+48*(P+vc)*dv
        G=48*P;assert G*h<1
        ecn=up((ec+h*(rin+rout))/(1-G*h)+jump)
        cert=certificate(v,nu,q,B,f,h);assert cert is not None
        tube=e/(1-Lip*h); Bmin=cert['Bmin'];db=(U+vc)*tube/2;b=Bmin-db;assert b>0
        Lq=48*(U+vc)+12*nu;Fmax=A1+Lq*tube;qrate=vc*A1/Bmin
        rate_tube=(tube*Fmax+vc*Lq*tube+(db/b)*U*Fmax+qrate*db)/b
        upper=q[1]+max(Q(0),q[2])*h+max(Q(0),q[3])*h*h/2+cert['Q4']*h**3/6+rate_tube
        windows.append(dict(start=i*h,end=(i+1)*h,local_defect=local,rounding_jump=jump,galerkin_error_end=en,full_error_end=ecn,omitted_rhs_norm=outside,inside_residual_bound=rin,outside_residual_bound=rout,rate_upper=upper,negative_entire_window=upper<0))
        v,e,ec=new,en,ecn
        print(i+1,'t',float((i+1)*h),'e',float(e),'full',float(ec),'rate upper',float(upper),flush=True)
    assert rows[0]['rate_lower']>0 and rows[1]['rate_upper']<0
    assert all(w['negative_entire_window'] for w in windows[1:])
    out=dict(scope='exact rational 124-mode Galerkin propagation; full periodic L2 estimate only conditional on smooth prefix; no R3 certificate',nu=nu,h=h,rows=rows,windows=windows)
    (HERE/'prop25_results.json').write_text(json.dumps(encode(out),indent=2))
if __name__=='__main__':main()

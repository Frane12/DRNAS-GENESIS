"""R3-34: geometric Hessian and dual residual bounds, exact rational comparison.
Whole-space heat reference of R3-33; not a PDE integration or general regularity proof.
"""
from fractions import Fraction as Q
from math import comb,factorial
import json
from pathlib import Path
import r3_33 as old
original=old.bounds
# r=|x|^2, h=x^2+y^2: Hessian squared = exp(-r)[h(r-3)^2+4r].
# Prove 1.8^2 exp(r) >= r(r^2-6r+13) using a degree-six Taylor polynomial.
N=6;c=[Q('3.24')/factorial(i) for i in range(N+1)];c[1]-=13;c[2]+=6;c[3]-=1
mins=[]
for j in range(400):
    a=Q(j,100);h=Q(1,100)
    t=[sum(c[k]*comb(k,i)*a**(k-i)*h**i for k in range(i,N+1)) for i in range(N+1)]
    mins.extend(sum(t[i]*Q(comb(k,i),comb(N,i)) for i in range(k+1)) for k in range(N+1))
assert min(mins)>0
# r>=4: c1*r+c2*r^2>=0 and c3*r^3+c4*r^4>=0; other terms nonnegative.
assert c[1]+4*c[2]>0 and c[3]+4*c[4]>0 and all(c[i]>0 for i in [0,2,4,5,6])
assert Q('.36788')*sum(Q(1,factorial(i)) for i in range(11))>1
# Dual residual norm is r0*sqrt(w/3), with r0 exact from R3-32.
assert Q('.257')**2*3>Q('.444')**2

def bounds(A,l,r,ref,nu):
    assert ref=='heat'
    _,_,r0,r1,P,P1=original(A,l,r,ref,nu);w=1+2*nu*l
    return old.up(Q('.36788')*A*old.negpow(w,Q(5,2))),old.up(Q('1.8')*A*old.negpow(w,3)),r0,r1,P,P1

def step(A,l,h,a,b,ref,nu):
    s,H,r0,r1,_,_=bounds(A,l,l+h,ref,nu)
    rm=old.up(Q('.257')*A*A*old.negpow(1+2*nu*l,Q(13,4)))
    aw0=old.up(old.ex(s*h)*(a+h*r0))
    # (a^2)'<=2s*a^2+rm^2/(2nu), dual residual and Young.
    aw1=old.up(old.root_interval(old.ex(2*s*h)*(a*a+h*rm*rm/(2*nu)),2)[1])
    aw=min(aw0,aw1)
    c=old.up(H*aw+r1);k=2*s;bw=old.up(old.ex(k*h)*(b+h*c));limit=2*old.PI_LO*nu*nu
    if aw*bw>=limit:return None
    theta=old.up(old.root_interval(aw*bw/limit,2)[1])
    if theta>=1:return None
    if aw==0:be=Q(0)
    else:
        d=nu*(1-theta)/aw**2;f=k*b+c-d*b**3;L=k-3*d*b*b
        I=h*old.ex(max(L,0)*h) if f>=0 else h/(1+max(-L,0)*h)
        be=old.up(min(bw,b+f*I));assert be>=0
    return aw,be,bw,theta,dict(s=s,H=H,r0=r0,r1=r1,dual_residual=rm,a_L2=aw0,a_dual=aw1)

def main():
    old.bounds=bounds;old.step=step;rows=[]
    for A,eps in [('.30','0'),('.32','0'),('.325','0'),('.33','0'),('.34','0'),('.35','0'),('.36','0'),('.38','0'),('.40','0'),('.32','.001'),('.32','.002'),('.32','.005'),('.34','.005'),('.35','.001'),('.30','.005'),('.30','.01'),('.30','.02'),('.32','.01'),('.31','.003'),('.31','.005'),('.385','0'),('.39','0'),('.395','0'),('.36','.005'),('.35','.01'),('.34','.02'),('.38','.001')]:
        x=old.run(Q(A),Q(eps),'heat',step_ratio=Q('.02'));rows.append(x)
        print(A,eps,x['status'],float(x['T']),x['steps'],float(x['total_ratio']),float(x['max_window_ratio']),flush=True)
    out=dict(scope='exact rational sufficient comparison, Gaussian family and perturbations, no general regularity',bernstein_min=min(mins),nu=old.NU,rows=rows)
    Path(__file__).with_name('r3_34_results.json').write_text(json.dumps(old.enc(out),indent=2))
if __name__=='__main__':main()

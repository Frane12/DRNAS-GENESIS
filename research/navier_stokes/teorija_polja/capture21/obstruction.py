"""CAPTURE21: exact obstruction to universal C >= c Z.
Full periodic 3D NS invariant class u=(U(y),0,w(x,y)).
U_t=nu U_yy; w_t=-U w_x+nu Delta w. No Galerkin truncation.
M scales the passive component, not the shear. At fixed nu and rho=1/2,
lambda_M=(3+M^-2)/4 when nu=1/16. As M->infinity, lambda->3/4,
all log derivatives of P and D through order two stay bounded,
Z~lambda^2 M^2/2, and log(rho)' -> -7/48. Hence no universal c>0.
This does not refute C>=0, or constants depending on initial energy.
"""
import argparse,json,math,importlib.util
from fractions import Fraction as F
from pathlib import Path
p=Path(__file__).resolve().parents[1]/'capture16'/'drift.py'
s=importlib.util.spec_from_file_location('exact_fourier',p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m)

def evaluate(M,nu=F(1,16),rho=F(1,2)):
    M=F(M);l=nu*(2+6*M*M)/(rho*M*M)
    U=m.scale(m.sin((0,1)),l)
    w=m.scale(m.add(m.sin((1,0)),m.scale(m.mul(m.cos((1,0)),m.sin((0,1))),-1)),l*M)
    U1=m.scale(m.lap(U),nu);U2=m.scale(m.lap(U1),nu)
    w1=m.add(m.scale(m.mul(U,m.deriv(w,0)),-1),m.scale(m.lap(w),nu))
    w2=m.add(m.add(m.scale(m.mul(U1,m.deriv(w,0)),-1),m.scale(m.mul(U,m.deriv(w1,0)),-1)),m.scale(m.lap(w1),nu))
    u=[U,U1,U2];v=[w,w1,w2]
    A=[m.deriv(x,1) for x in u];B=[m.deriv(x,0) for x in v];C=[m.deriv(x,1) for x in v]
    p=[];d=[]
    for j in range(3):
        p.append(-sum(F(math.factorial(j),math.factorial(i)*math.factorial(k)*math.factorial(j-i-k))*m.prod(A[i],B[k],C[j-i-k]) for i in range(j+1) for k in range(j-i+1)))
        d.append(nu*sum(math.comb(j,i)*(m.prod(m.lap(u[i]),m.lap(u[j-i]))+m.prod(m.lap(v[i]),m.lap(v[j-i]))) for i in range(j+1)))
    Z=(m.prod(m.deriv(U,1),m.deriv(U,1))+m.prod(m.deriv(w,0),m.deriv(w,0))+m.prod(m.deriv(w,1),m.deriv(w,1)))/2
    E=(m.prod(U,U)+m.prod(w,w))/2
    assert Z==l*l*(F(1,4)+M*M/2)
    assert p[0]==l**3*M*M/4 and d[0]==nu*l*l*(1+3*M*M)/2 and d[0]/p[0]==rho
    assert p[1]/p[0]==5*l/4-4*nu
    assert d[1]/d[0]==(3*l*M*M-2*nu*(1+5*M*M))/(1+3*M*M)
    drift=d[1]/d[0]-p[1]/p[0]
    cd=d[2]/d[0]-(d[1]/d[0])**2;cp=p[2]/p[0]-(p[1]/p[0])**2
    curv=cd-cp;gain=(p[0]-d[0])/Z;stretch=p[0]/(2*Z)
    assert p[0]>d[0]>0 and drift<0
    return dict(M=str(M),nu=str(nu),rho=str(rho),lambda_=str(l),Z=str(Z),E=str(E),P=str(p[0]),D=str(d[0]),
                log_rho_dot=str(drift),logD_curvature=str(cd),logP_curvature=str(cp),C=str(curv),
                CZ=str(curv/Z),CZ_float=float(curv/Z),C_float=float(curv),drift_float=float(drift),
                C_over_stretch_squared=float(curv/stretch**2),
                b_theta_float=float((curv-drift*gain/2)/Z),
                below_two=curv<2*Z,positive_curvature=curv>0,
                P_jets=[str(x) for x in p],D_jets=[str(x) for x in d])
def main():
    a=argparse.ArgumentParser();a.add_argument('--out',type=Path,required=True);args=a.parse_args()
    rows=[evaluate(M) for M in (1,2,4,8,16,32,64,128,256,512,1024)]
    assert rows[0]['CZ']=='713/192'
    assert rows[1]['CZ']=='1327793/1028196'
    assert rows[1]['below_two'] and rows[-1]['CZ_float']<1e-5
    for o in rows:print('EXACT_PASSIVE '+json.dumps(o),flush=True)
    # Independent rho variations, same fixed viscosity. A local barrier must survive every admissible state.
    extra=[evaluate(M,rho=r) for r in (F(1,8),F(1,4),F(2,3)) for M in (1,2,4,16,64,256)]
    for o in extra:print('EXACT_OTHER_RHO '+json.dumps(o),flush=True)
    result=dict(capture_version=21,status='EXACT_OBSTRUCTION',universal_positive_c_refuted=True,
                universal_nonnegative_curvature_refuted=False,
                proof='At fixed nu and rho=1/2, lambda stays bounded and converges. U independent of M except lambda; w and all time jets are linear in M. P jets scale as M^2 times continuous functions of lambda; D jets are sums of an M-independent term and an M^2 term, with positive leading denominators. C bounded, Z diverges. log rho derivative tends to -7/48.',
                rows=rows,other_rho=extra)
    args.out.mkdir(parents=True,exist_ok=True)
    (args.out/'summary.json').write_text(json.dumps(result,indent=2,allow_nan=False))
    print('EXACT_OBSTRUCTION PASS '+json.dumps(dict(cases=len(rows)+len(extra),below_two=sum(x['below_two'] for x in rows+extra),negative_curvature=sum(not x['positive_curvature'] for x in rows+extra))),flush=True)
if __name__=='__main__':main()

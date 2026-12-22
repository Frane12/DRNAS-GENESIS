"""LOCAL-GLOBAL-MISMATCH28: exact compatibility checks on archived Fourier fields."""
import argparse, io, json, math, sys
from pathlib import Path
import numpy as np
from scipy.fft import rfftn,irfftn
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'GEOMETRIC-EFFICIENCY23'))
from replay import archive,pick
from pairs import pad
SLOTS=((0,0),(1,1),(2,2),(0,1),(0,2),(1,2))
def dot(p,q):
    return sum(a*b for a,b in zip(p,q))
def mv(S,p):
    return [S[0]*p[0]+S[3]*p[1]+S[4]*p[2], S[3]*p[0]+S[1]*p[1]+S[5]*p[2], S[4]*p[0]+S[5]*p[1]+S[2]*p[2]]
def measure(v,n,trace,nu,retained):
    k1=np.rint(np.fft.fftfreq(n)*n)
    k=(k1[:,None,None],k1[None,:,None],np.arange(n//2+1)[None,None,:])
    k2=sum(p*p for p in k); one=np.where(k2>0,k2,1.)
    def inv(a):return irfftn(a,s=(n,n,n),axes=(-3,-2,-1),norm='forward',workers=2)
    def forward(a):return rfftn(a,axes=(-3,-2,-1),norm='forward',workers=2)
    wc=[1j*(k[i-2]*v[i-1]-k[i-1]*v[i-2]) for i in range(3)]
    weights=np.ones(n//2+1);weights[1:-1]=2
    def inner(a,b):return float(sum(np.sum(np.real(x*np.conj(y))*weights) for x,y in zip(a,b)))
    E=inner(v,v)/2; Z=inner(wc,wc)/2; D=float(sum(np.sum(k2*abs(p)**2*weights) for p in wc))
    assert math.isclose(E,trace['E'],rel_tol=1e-10)
    assert math.isclose(Z,trace['G']/2,rel_tol=1e-10)
    assert math.isclose(D,trace['P'],rel_tol=1e-10)
    state_mask=np.maximum(np.maximum(abs(k[0]),abs(k[1])),abs(k[2]))
    total_support=int(np.max(state_mask[np.any(v!=0,axis=0)],initial=0))
    assert total_support<=retained and n>4*total_support, 'quadratic source cannot be represented without aliasing'
    assert np.max(abs(dot(k,v)),initial=0)<2e-10
    u=[inv(p) for p in v];w=[inv(p) for p in wc]
    rot=[forward(u[i-2]*w[i-1]-u[i-1]*w[i-2]) for i in range(3)];del u
    kp=dot(k,rot)/one
    N=[c-j*kp for c,j in zip(rot,k)];del rot,kp
    for p in N:p[0,0,0]=0
    assert abs(inner(v,N))<2e-10
    assert np.max(abs(dot(k,N)),initial=0)<2e-10
    kv=[k2*vj for vj in v]
    prod=inner(kv,N)
    assert math.isclose(prod,trace['I'],rel_tol=1e-8,abs_tol=1e-9)
    C=[a-(Z/E)*b for a,b in zip(kv,v)]
    normC=inner(C,C)
    dot_rate=(prod-nu*D+2*nu*Z*Z/E)/E
    global_out={}
    mask=state_mask<=retained
    for mode,Pn in [('full',N),('cutoff_projected',[p*mask for p in N])]:
        nn=inner(Pn,Pn)
        mm=[p-q/(2*nu) for p,q in zip(C,Pn)]
        m2=inner(mm,mm)
        assert math.isclose(m2,normC-prod/nu+nn/(4*nu**2),rel_tol=1e-9,abs_tol=1e-9)
        assert math.isclose((nn/(4*nu)-nu*m2)/E,dot_rate,rel_tol=1e-9,abs_tol=1e-9)
        global_out[mode]=dict(N_squared=nn,global_m_squared=m2,injection=nn/(4*nu*E),removal=nu*m2/E)
    del N,Pn,C,mm,kv,state_mask,mask
    Sc=[.5j*(k[j]*v[i]+k[i]*v[j]) for i,j in SLOTS]
    S=[inv(p) for p in Sc];r2=dot(w,w); r=np.sqrt(r2); live=r>0
    invr=np.divide(1.,r,out=np.zeros_like(r),where=live)
    x=[w_i*invr for w_i in w]; sx=mv(S,x); a=dot(x,sx); ap=np.maximum(a,0)
    active=ap>0; weight=r2*ap
    src=sum((1 if i<3 else 2)*s*s for i,s in enumerate(S))-.5*r2
    pk=forward(src)/one;del src
    px=[inv(1j*kj*pk) for kj in k];del pk
    dp=dot(x,px);del px
    norm_grad=norm_press=inner_grad_press=norm_residual=norm_perp=0.
    dal=[]
    for kj,xj in zip(k,x):
        dw=[inv(1j*kj*p) for p in wc]; dS=[inv(1j*kj*p) for p in Sc]
        ax=dot(x,mv(dS,x))+2*invr*(dot(dw,sx)-a*dot(dw,x))
        ax=np.where(active,ax,0.)
        b=xj*dp/(2*nu)
        norm_grad+=float(np.mean(weight*ax*ax)); norm_press+=float(np.mean(weight*b*b))
        inner_grad_press+=float(np.mean(weight*ax*b)); norm_residual+=float(np.mean(weight*(ax-b)**2))
        dal.append(ax);del dw,dS,b
    para=dot(dal,x)
    norm_perp=float(sum(np.mean(weight*(p-xj*para)**2) for p,xj in zip(dal,x)))
    assert math.isclose(norm_residual,norm_grad+norm_press-2*inner_grad_press,rel_tol=1e-10,abs_tol=1e-9)
    assert norm_residual+1e-10>=norm_perp
    return dict(n_readout=n,source_axis_support=total_support,dynamics_axis_cutoff=retained,nu=nu,E=E,Z=Z,D=D,P=prod,
       F=(prod-nu*D)/Z**2,Z_over_E=Z/E,Z_over_E_prime=dot_rate,centered_viscous_squared=normC,
       global_mismatch=global_out,
       laplacian_check_error=normC-(D-2*Z*Z/E),
       local=dict(alpha_positive_volume=float(np.mean(active)),weight_mean=float(weight.mean()),alignment_gradient_sq=norm_grad,
                  longitudinal_pressure_sq=norm_press,alignment_pressure_inner=inner_grad_press,
                  mismatch_sq=norm_residual,contribution_to_B_align=-6*nu*norm_residual,
                  irreducible_perpendicular_sq=norm_perp))
def history(tr,nu):
    rows=tr['rows']
    t=np.array([r['t'] for r in rows]);E=np.array([r['E'] for r in rows]);Z=np.array([r['G']/2 for r in rows])
    P=np.array([r['I'] for r in rows]);D=np.array([r['P'] for r in rows]);H=P-nu*D; sg=H+2*nu*Z**2/E
    assert (np.diff(t)>0).all() and (E>0).all() and (Z>0).all()
    # Only the net global source is observable on the scalar history.
    v=sg/Z; prefix=np.r_[0,np.cumsum(np.diff(t)*(v[:-1]+v[1:])/2)]
    obs=np.log((Z/E)/(Z[0]/E[0]))
    sign=(H<=0)&(sg>0)
    return dict(n=len(t),t0=float(t[0]),T=float(t[-1]),S_g_over_Z_prefix_max=float(prefix.max()),
       largest_log_c_defect=float(np.max(abs(prefix-obs))),inactive_but_c_rising_samples=int(np.sum(sign)),
       H_positive_samples=int(np.sum(H>0)),initial_c=float(Z[0]/E[0]),terminal_c=float(Z[-1]/E[-1]),
       peak_c=float(np.max(Z/E)),peak_c_t=float(t[np.argmax(Z/E)]),terminal_H=float(H[-1]),
       terminal_S_g=float(sg[-1]),cumulative_separate_m_or_local_square='unavailable: only two archived Fourier states')

def replay(z,readout):
    tr=json.loads(pick(z,'trace.json'));n=int(tr['n']);nu=float(tr['nu']);out={}
    # Active solver retains axis |k_j| < n/3 (checked in source); use only its exact integer cutoff.
    retained=(n-1)//3
    for k,i in [('initial',0),('checkpoint',-1)]:
        with np.load(io.BytesIO(pick(z,k+'.npz')),allow_pickle=False) as dat:
            a=dat['v'];ns=int(dat['n'])
        nn=readout if i==-1 else n
        if ns!=nn:a=pad(a,nn)
        ti=tr['rows'][i];out[k]={'t':ti['t'],'result':measure(a,nn,ti,nu,retained)}
    out['history']=history(tr,nu)
    return out
def main():
    p=argparse.ArgumentParser();p.add_argument('--zip',action='append',default=[],required=True);p.add_argument('--readout',type=int,default=256);a=p.parse_args()
    o={}
    for opt in a.zip:
        k,f=opt.split('=',1)
        with archive(Path(f).read_bytes(),k) as z:o[k]=replay(z,a.readout)
    print(json.dumps(o,indent=2,allow_nan=False))
if __name__=='__main__':main()

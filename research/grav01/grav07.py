"""GRAV07: local KGB bounce search, exact rational gates and finite ODE tests."""
import json
from fractions import Fraction as Q
import numpy as np
from scipy.integrate import solve_ivp
import sympy as s

def run():
    t=s.symbols('t', real=True); a,N,p=[s.Function(z)(t) for z in ('a','N','phi')]; b,v,H,d,A,V,Vp=s.symbols('b v H d A V Vp',real=True)
    U=s.Function('V')(p); da=s.diff(a,t); dp=s.diff(p,t)
    L=-3*a*da**2/N+a**3*dp**2/(2*N)-N*a**3*U+b*a**2*da*dp**3/N**3
    unit={N:1,s.diff(N,t):0}; sub={da:a*H,s.diff(a,t,2):a*(A+H**2),dp:v,s.diff(p,t,2):d,U:V,s.diff(U,p):Vp}
    C=s.factor((s.diff(L,N)/a**3).subs(unit).subs(sub,simultaneous=True))
    E=s.factor(((s.diff(s.diff(L,da),t)-s.diff(L,a))/(-3*a**2)).subs(unit).subs(sub,simultaneous=True))
    J=s.factor(((s.diff(s.diff(L,dp),t)-s.diff(L,p))/a**3).subs(unit).subs(sub,simultaneous=True))
    checks={'constraint':s.expand(C-(3*H**2-v*v/2-V-3*b*H*v**3))==0,'acceleration':s.expand(E-C-(2*A+v*v+3*b*H*v**3-b*v*v*d))==0,'scalar_equation':s.expand(J-((1+6*b*H*v)*d+3*b*v*v*A+3*H*(v+3*b*H*v*v)+Vp))==0}
    if not all(checks.values()):raise AssertionError(checks)
    # Search fixed v=1 rational initial data for strict local gates.
    rows=[]; total=0; bounce=0
    for B in [Q(i,4) for i in range(1,17)]:
      for d0 in [Q(i,20) for i in range(1,61)]:
        total+=1; hd=(B*d0-1)/2
        if hd<=0:continue
        bounce+=1; theta=-B/2; td=hd-3*B*d0/2
        G=Q(1,2)/theta**2+3; F=-td/theta**2-1; cs=F/G
        if G>0 and 0<cs<=1:
          rows.append((B,d0,hd,G,F,cs,-d0-3*B*hd))
    target=(Q(2),Q(3,5)); chosen=next(row for row in rows if row[:2]==target)
    B,D,hd,G,F,cs,slope=map(float,chosen)
    def rhs(t,y):
      a,h,p,v=y; X=v*v/2
      mat=np.array([[2.,-B*v*v],[3*B*v*v,1+6*B*h*v]])
      hd,dd=np.linalg.solve(mat,[-v*v-3*B*h*v**3,-3*h*(v+3*B*h*v*v)-slope])
      return np.array([a*h,hd,v,dd])
    def diag(y):
      a,h,p,v=y; X=v*v/2; _,hd,_,dd=rhs(0,y); th=h-B*v*X; thd=hd-3*B*X*dd
      sigma=X+12*B*h*v*X-3*h*h
      gs=sigma/th**2+3; fs=h/th-thd/th**2-1
      C=3*h*h-X-(-.5+slope*p)-3*B*h*v**3
      return [h,a,hd,gs,fs,fs/gs,th,C]
    outputs=[]; sample_rows=[]
    for T in [.05,.1,.2,.5,1.]:
      try:
        neg=solve_ivp(rhs,[0,-T],[1,0,0,1],t_eval=np.linspace(0,-T,501),rtol=1e-11,atol=1e-13,method='DOP853');pos=solve_ivp(rhs,[0,T],[1,0,0,1],t_eval=np.linspace(0,T,501),rtol=1e-11,atol=1e-13,method='DOP853')
        if not (neg.success and pos.success): outputs.append({'T':T,'completed':False});continue
        ts=np.r_[neg.t[::-1],pos.t[1:]]; ys=np.c_[neg.y[:,::-1],pos.y[:,1:]]; ds=np.array([diag(y) for y in ys.T]);
        out=dict(T=T,completed=True,min_G=float(ds[:,3].min()),min_F=float(ds[:,4].min()),min_cs2=float(ds[:,5].min()),max_cs2=float(ds[:,5].max()),min_abs_theta=float(np.abs(ds[:,6]).min()),max_constraint=float(np.abs(ds[:,7]).max()),H_start=float(ds[0,0]),H_end=float(ds[-1,0]),min_a=float(ds[:,1].min()))
        out['sample_gate']=bool(out['min_G']>0 and out['min_F']>0 and out['max_cs2']<=1 and out['min_abs_theta']>1e-6 and out['H_start']<0<out['H_end']); outputs.append(out)
        if T==.1:sample_rows=[dict(t=float(t),H=float(row[0]),a=float(row[1]),cs2=float(row[5])) for t,row in zip(ts[::100],ds[::100])]
      except (ValueError, np.linalg.LinAlgError,ZeroDivisionError) as e:outputs.append({'T':T,'completed':False,'error':str(e)})
    return {'symbolic_checks':checks,'grid':{'total':total,'bounce':bounce,'local_gates':len(rows)},'chosen':dict(zip(['b','ddot_phi','Hdot','Gs','Fs','cs2','V_slope'],map(str,chosen))),'intervals':outputs,'samples':sample_rows,'physical_validation':False,'nhc_status':'UNKNOWN','scope':'Cubic Horndeski KGB, canonical scalar and linear potential, flat FLRW, Planck units. Exact local gates and sampled finite evolution; not global completeness, strong coupling, or black hole proof.'}
if __name__=='__main__':print(json.dumps(run(),indent=2))

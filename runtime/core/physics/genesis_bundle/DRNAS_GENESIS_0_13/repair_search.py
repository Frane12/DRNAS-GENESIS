"""GENESIS 0.8: proof-guided relaxation of a failed two-field action.
The generator explores a finite, author-specified repair grammar. Certificates
concern the classical principal symbol on the normalized component unit ball.
"""
from fractions import Fraction as F
from pathlib import Path
import argparse, hashlib, json, time, math
import numpy as np
import sympy as sp
ROOT=Path(__file__).resolve().parent

def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def validate(t):
    assert set(t)=={'schema','goal','previous_result','denominator','max_a_numerator','max_e_numerator','energy_margin','seed','background_count','directions_per_background'}
    assert t['schema']==1 and t['goal']=='reentrant_transverse_luminality_relax_background'
    assert t['previous_result']=='results_0_7.json'
    for k,lo,hi in [('denominator',16,4096),('max_a_numerator',1,128),('max_e_numerator',1,256),('seed',0,2**32-1),('background_count',1,2048),('directions_per_background',1,16)]:
        assert type(t[k]) is int and lo<=t[k]<=hi
    assert 0<F(t['energy_margin'])<1

def obstruction():
    A,T,b=sp.symbols('A T b',real=True); f,h=sp.Function('f'),sp.Function('h'); S=b*A; D=-b*b*T*T/4
    L=S/2+f(S)*D+h(S)*D*D
    leading=sp.factor(sp.expand(sp.hessian(L,(A,T)).det()).coeff(T,2))
    fs=sp.diff(f(S),A)/b; fss=sp.diff(f(S),A,2)/b**2
    expected=b**6*(f(S)*fss-2*fs**2)/8
    assert sp.simplify(leading-expected)==0
    x,c,n=sp.symbols('x c n',positive=True)
    g=-c*x**n
    factor=sp.simplify((g*sp.diff(g,x,2)-2*sp.diff(g,x)**2)/(c*c*x**(2*n-2)))
    assert sp.simplify(factor+n*(n+1))==0
    return {'null_hessian_det_T2':str(leading),'analytic_root_factor':str(factor),'scope':'L=S/2+D*f(S)+O(D^2) analytic; isolated nontrivial interior zero of f with a stable homogeneous neighbourhood implies violation arbitrarily nearby; any analytic higher D terms do not affect T^2 coefficient.'}

def symbolic(r):
    X,Y,Z,e,a,R,z,w,t=sp.symbols('X Y Z e a R z w t',real=True)
    S=X+Y;D=X*Y-Z**2
    # Rotate the null contraction of the two background gradients to (1,0).
    # Null variation of gradients changes Gram entries by (2z,0,w)*t.
    L=S/2+e*S**2-a*D*(S-R)**2
    variation=L.subs({X:X+2*z*t,Z:Z+w*t},simultaneous=True)
    Q=sp.hessian(sp.expand(variation).coeff(t,2),(z,w))/2
    Fbound=3*X*Y+2*Y**2-2*R*Y+3*Z**2
    assert sp.simplify(Q.det()-4*a*(S-R)**2*(e-a*Fbound))==0
    assert sp.simplify(Q[0,0]-4*(e-a*(D+2*Y*(S-R))))==0
    assert sp.simplify(Q[1,1]-a*(S-R)**2)==0
    # The off diagonal vanishes at S=R, and Q11 >= 0 follows independently of dividing by (S-R)^2.
    s=sp.symbols('s',nonnegative=True)
    # Bound Fbound by 6(1-b2)b2+2b2^2+2R*b2; R in (0,1).
    b2=sp.symbols('b2',real=True)
    poly=6*(1-b2)*b2+2*b2*b2+2*R*b2
    maxbound=(6+2*R)**2/16
    assert sp.simplify(maxbound-poly-4*(b2-(6+2*R)/8)**2)==0
    return {'null_quadratic_matrix':[[str(sp.factor(v)) for v in row] for row in Q.tolist()],
        'determinant':str(sp.factor(Q.det())),'gram_bound':str(maxbound),
        'homogeneous':{'parallel_c2':'(1+4*e*S)/(1+12*e*S)','transverse_c2':'1-2*a*S*(S-r)^2/(1+4*e*S)'},
        'energy_bound':'12*e + a*(3*(1+r)^2+2+9*(1+r))','checked_r':str(r)}

def search(t, previous, budget, deadline):
    assert previous['status']=='HOMOGENEOUS_CANDIDATE_REFUTED_AS_GLOBAL_SUBLUMINAL'
    root=F(previous['selected']['root']); old_a=-F(previous['selected']['f'][2]);assert 0<root<1 and old_a>0
    assert len(previous['counterexamples'])>0 and all(x['witness']['status']=='EXACT_SUPERLUMINAL_COUNTEREXAMPLE' for x in previous['counterexamples'])
    # Enumerate possible single-monomial background corrections S^p. For p>2,
    # F'' vanishes at S=0; the sufficient uniform bound is strictly positive.
    powers=[2,3,4,5,6]
    rejected=[{'power':p,'reason':'F_second_at_zero_is_zero; cannot meet positive uniform sufficient bound'} for p in powers if p!=2]
    Hmax=(6+2*root)**2/16;R=1+root;C=3*R*R+2+9*R
    margin=F(t['energy_margin']);den=t['denominator']
    accepted=[];counts=dict(grid=0,null_bound=0,energy_bound=0)
    complete=True
    for ai in range(1,t['max_a_numerator']+1):
        for ei in range(t['max_e_numerator']+1):
            if counts['grid']>=budget or time.monotonic()>deadline:complete=False;break
            counts['grid']+=1;a=F(ai,den);e=F(ei,den)
            if e<a*Hmax:continue
            counts['null_bound']+=1
            h=12*e+a*C
            if h>1-margin:continue
            counts['energy_bound']+=1
            s=root/3;dip=2*a*s*(s-root)**2/(1+4*e*s)
            accepted.append((dip,-e,a,h))
        if not complete:break
    out={'root':str(root),'old_a':str(old_a),'grammar':{'background_powers':powers,'excluded_by_uniform_sufficient_bound':rejected,'selected_power':2,'scale_interaction':'rational grid','higher_D_terms':'retained in no-go; not searched in repair'},'counts':counts,'complete':complete,'null_ratio_bound':str(Hmax),'hessian_interaction_factor':str(C)}
    if not complete or not accepted:return out
    dip,ne,a,h=max(accepted);e=-ne
    out['selected']={'a':str(a),'e':str(e),'r':str(root),'dip_at_r_over_3_c2':str(dip),'hessian_norm_upper':str(h),'energy_lower':str(1-h),'null_margin':str(e-a*Hmax)}
    out['objective']='maximize exact transverse squared-speed dip at S=r/3; tie minimize e; uniform energy margin required'
    # Pareto curve: maximum dip among candidates for each e (all exact fractions).
    by_e={}
    for v in accepted:
        if v[1] not in by_e or v>by_e[v[1]]:by_e[v[1]]=v
    frontier=[];best=F(-1)
    for ne,v in sorted(by_e.items(),reverse=True):
        if v[0]>best:
            best=v[0];frontier.append({'e':str(-ne),'a':str(v[2]),'dip':str(v[0]),'energy_lower':str(1-v[3])})
    out['pareto']=frontier
    return out

eta=np.diag([1.,-1.,-1.,-1.]);Z4=np.zeros((4,4));HX=np.block([[2*eta,Z4],[Z4,Z4]]);HY=np.block([[Z4,Z4],[Z4,2*eta]]);HZ=np.block([[Z4,eta],[eta,Z4]]);HS=HX+HY

def hessian(bg,a,e,r):
    x,y=bg;X=x@eta@x;Y=y@eta@y;Z=x@eta@y;S=X+Y;D=X*Y-Z*Z
    gx=np.r_[2*eta@x,np.zeros(4)];gy=np.r_[np.zeros(4),2*eta@y];gz=np.r_[eta@y,eta@x];gs=gx+gy
    gd=Y*gx+X*gy-2*Z*gz
    hd=Y*HX+X*HY-2*Z*HZ+np.outer(gx,gy)+np.outer(gy,gx)-2*np.outer(gz,gz)
    g=S-r
    return HS/2+2*e*(np.outer(gs,gs)+S*HS)-a*(g*g*hd+D*(2*np.outer(gs,gs)+2*g*HS)+2*g*(np.outer(gd,gs)+np.outer(gs,gd)))

def direction_blocks(H,n):
    T=np.zeros((8,2));P=T.copy();T[0,0]=T[4,1]=1;P[1:4,0]=P[5:8,1]=n
    K=T.T@H@T;G=-P.T@H@P;B=T.T@H@P+P.T@H@T
    return K,B,G

def panel(t,selected,deadline):
    a,e,r=(float(F(selected[k])) for k in ('a','e','r'))
    rng=np.random.default_rng(t['seed']);n=t['background_count'];dirs=t['directions_per_background']
    A=rng.normal(size=(n,8));A/=np.linalg.norm(A,axis=1)[:,None];A*=rng.uniform(0,1,size=(n,1))**(1/8);A[::4]/=np.linalg.norm(A[::4],axis=1)[:,None]
    A=A.reshape(-1,2,4)
    # fixed controls: homogeneous, transverse spacelike, near-crossed and original witness.
    controls=np.array([[[0.5,0,0,0],[0,1/16,0,0]],[[math.sqrt(r),0,0,0],[0,0,0,0]],[[0.1,0,0,0],[0,0,math.sqrt(.99),0]],[[0,1/math.sqrt(2),0,0],[0,0,1/math.sqrt(2),0]]])
    A=np.concatenate((controls,A),axis=0)
    tally=dict(backgrounds=0,directions=0,positive_full_energy=0,real_causal_directions=0,min_energy=float('inf'),min_null=float('inf'),max_speed=0.)
    rows=[];space=[1,2,3,5,6,7];tm=[0,4]
    for i,bg in enumerate(A):
        if time.monotonic()>deadline:break
        H=hessian(bg,a,e,r);K0=H[np.ix_(tm,tm)];G0=-H[np.ix_(space,space)]
        energy=min(np.linalg.eigvalsh(K0)[0],np.linalg.eigvalsh(G0)[0]);tally['min_energy']=min(tally['min_energy'],float(energy));tally['backgrounds']+=1;tally['positive_full_energy']+=int(energy>1e-9)
        directions=rng.normal(size=(dirs,3));directions/=np.linalg.norm(directions,axis=1)[:,None];directions[0]=[1,0,0]
        worst=0.;least=float('inf')
        for nv in directions:
            K,B,G=direction_blocks(H,nv)
            null=min(np.linalg.eigvalsh(K-B-G)[0],np.linalg.eigvalsh(K+B-G)[0]);least=min(least,float(null));tally['min_null']=min(tally['min_null'],float(null));tally['directions']+=1
            ev=np.linalg.eigvals(np.block([[np.zeros((2,2)),np.eye(2)],[np.linalg.solve(K,G),np.linalg.solve(K,B)]]));speed=float(max(abs(ev.real)));worst=max(worst,speed);tally['max_speed']=max(tally['max_speed'],speed);tally['real_causal_directions']+=int(max(abs(ev.imag))<1e-9 and speed<=1+1e-9 and null>=-1e-9 and energy>1e-9)
        rows.append({'background':bg.tolist(),'energy_min':float(energy),'null_min':least,'max_speed':worst})
    tally['complete']=tally['backgrounds']==len(A);tally['rows']=rows;return tally

def homogeneous(selected):
    a,e,r=(float(F(selected[k])) for k in ('a','e','r'));s=2*r/(3+math.sqrt(9+32*e*r))
    # 8e S^2+3S-r=0. root=2r/(3+sqrt(9+32er)).
    assert abs(8*e*s*s+3*s-r)<1e-12
    perp=lambda s:math.sqrt(1-2*a*s*(s-r)**2/(1+4*e*s))
    par=lambda s:math.sqrt((1+4*e*s)/(1+12*e*s))
    return {'first_dip_S':s,'first_dip_v_over_c':perp(s),'return_S':r,'at_return_parallel_v_over_c':par(r),'at_return_transverse_v_over_c':perp(r),'at_S1_transverse_v_over_c':perp(1),'at_S1_parallel_v_over_c':par(1)}

def run(t,budget,seconds):
    validate(t);deadline=time.monotonic()+seconds
    prev=ROOT/t['previous_result'];old=json.loads(prev.read_text())
    result=search(t,old,budget,deadline);result['previous_sha256']=sha(prev)
    if not result['complete'] or 'selected' not in result or time.monotonic()>deadline:
        result['status']='UNKNOWN_OR_NO_CERTIFIED_GRID_CANDIDATE';return result
    result['obstruction']=obstruction();result['symbolic']=symbolic(F(result['root']));result['homogeneous']=homogeneous(result['selected'])
    result['panel']=panel(t,result['selected'],deadline)
    result['status']='BOUNDED_CLASSICAL_PRINCIPAL_SYMBOL_CERTIFICATE' if result['panel']['complete'] and result['panel']['directions']==result['panel']['real_causal_directions'] else 'PANEL_INCOMPLETE_OR_FAILED'
    return result

def main():
    p=argparse.ArgumentParser();p.add_argument('task');p.add_argument('--seconds',type=float,default=60);p.add_argument('--budget',type=int,default=10000);p.add_argument('--audit');args=p.parse_args()
    if not 0<args.seconds<=600 or not 1<=args.budget<=100000:p.error('budget')
    task=json.loads(Path(args.task).read_text());validate(task)
    result=run(task,args.budget,args.seconds);result['task_sha256']=sha(args.task);result['source_sha256']=sha(__file__)
    if args.audit:
        old=json.loads(Path(args.audit).read_text());ok=result==old;print(json.dumps({'status':'VERIFIED_REPLAY' if ok else 'REJECTED_REPLAY'}));return 0 if ok else 1
    print(json.dumps(result,indent=2));return 0
if __name__=='__main__':raise SystemExit(main())

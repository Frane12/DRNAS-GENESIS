"""0.9: derive polynomial background repairs from a symbolic null-cone bound.
The grammar and proof tactics are finite and authored; the coefficients are synthesized.
"""
import argparse, hashlib, json, math, time
from fractions import Fraction as Q
from pathlib import Path
import sympy as sp
import numpy as np
from repair_search import direction_blocks, HS, HX, HY, HZ, eta
ROOT=Path(__file__).resolve().parent
S,D=sp.symbols('S D',real=True)
X,Y,Z,r,a,k,z,w,t=sp.symbols('X Y Z r a k z w t',real=True)

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def rat(v):return sp.Rational(v.numerator,v.denominator) if isinstance(v,Q) else sp.Rational(v)
def frac(v):return Q(str(v))
def coeffs(p):
    p=sp.Poly(sp.expand(p),S);return [frac(p.nth(i)) for i in range(p.degree()+1)]
def polyval(c,s):return sum(v*s**i for i,v in enumerate(c))
def derivative(c):return [i*c[i] for i in range(1,len(c))]
def scale(c,v):return [x*v for x in c]
def add(c,d):return [x+y for x,y in zip(c+[Q(0)]*max(0,len(d)-len(c)),d+[Q(0)]*max(0,len(c)-len(d)))]

def derive(root):
    # Re-derive Q from an abstract background F, not a prescribed S^2 repair.
    F=sp.Function('F');s=X+Y;d=X*Y-Z**2
    L=F(s)-a*d*(s-r)**2
    variation=sp.expand(L.subs({X:X+2*z*t,Z:Z+w*t},simultaneous=True))
    second=sp.diff(variation,t,2).subs(t,0)/2
    Qm=(sp.hessian(second,(z,w))/2).applyfunc(sp.simplify)
    f2=sp.diff(F(s),X,2)
    dm=sp.factor(Qm.det().subs(f2,2*k))
    # Solve determinant for background second derivative /2.
    critical=sp.factor(sp.solve(dm,k)[0]);W=sp.cancel(critical/a)
    assert sp.expand(dm-4*a*(s-r)**2*(k-a*W))==0
    assert sp.simplify(Qm[0,0].subs(f2,2*k)-4*(k-a*(W-4*Z**2)))==0
    assert sp.simplify(Qm[1,1]-a*(s-r)**2)==0
    # Gram difference is bounded by unit Euclidean component norm:
    # |(X-Y)+2iZ| <= sum_i |u_i+i v_i|^2 <= 1.
    # Substitute the resulting upper bound on Z^2, then maximize quadratic in Y.
    W_s=sp.expand(W.subs(X,S-Y));zcoeff=W_s.coeff(Z,2);assert zcoeff>=0
    wy=sp.expand(W_s.subs(Z**2,(1-(S-2*Y)**2)/4));opt=sp.solve(sp.diff(wy,Y),Y)[0]
    assert sp.diff(wy,Y,2)<0
    env=sp.expand(wy.subs(Y,opt));square=sp.factor(env-wy);assert sp.simplify(square-4*(Y-opt)**2)==0
    # Maximum of convex envelope occurs at an endpoint.
    er=env.subs(r,rat(root));assert sp.diff(er,S,2)>0
    uniform=max(er.subs(S,-1),er.subs(S,1))
    assert uniform>0
    # Generate F corrections by integrating the minimum certified F'' twice.
    uniform_poly=sp.integrate(sp.integrate(2*uniform,S),S)
    conditional_poly=sp.integrate(sp.integrate(2*er,S),S)
    # Diagnostics: analytic obstruction from archived reentry, independently reproduce leading term.
    u,b,v=sp.symbols('u b v',real=True);f=sp.Function('f');h=sp.Function('h')
    s0=b*u;d0=-b*b*v*v/4
    old=s0/2+d0*f(s0)+d0*d0*h(s0)
    lead=sp.factor(sp.expand(sp.hessian(old,(u,v)).det()).coeff(v,2))
    fp=sp.diff(f(s0),u)/b;fpp=sp.diff(f(s0),u,2)/b**2
    assert sp.simplify(lead-b**6*(f(s0)*fpp-2*fp**2)/8)==0
    diagnosis={'incompatible_requirements':['exact_homogeneous_invisibility','nontrivial_analytic_interior_reentry','subluminality_on_neighbourhood'], 'scope':'L=S/2+D*f(S)+O(D^2); positive-energy homogeneous neighbourhood; isolated zero of f', 'old_leading_null_determinant':str(lead),'analytic_root_factor':'-n*(n+1)*C**2 for root order n>=1', 'relaxation_policy':'retain reentry and bounded stability/causality; relax invisibility', 'other_branch':'retain invisibility, remove reentry (constant negative f); bounded analytic certificate and exact audit'}
    proof={'Q':[[str(sp.factor(x)) for x in row] for row in Qm.tolist()],'required_F_second_over_2':str(critical),'W':str(W),'gram_majorant':str(wy),'maximizer_Y':str(opt),'envelope':str(env),'square_gap':str(square),'uniform_max':str(uniform),'conditional_background_polynomial':str(conditional_poly)}
    return coeffs(uniform_poly),coeffs(conditional_poly),proof,diagnosis

def energy_bound(c,scale_a,root):
    # Component unit ball: ||Hess S^n||<=2*n*(2*n-1). D bounds from wedge.
    R=1+root
    return sum(abs(v)*2*i*(2*i-1) for i,v in enumerate(c) if i>=2)+scale_a*(3*R*R+2+9*R)

def search(task,root,uniform,conditional,budget,deadline):
    den=task['denominator'];m=task['mix_denominator'];margin=Q(task['energy_margin']);s=root/3
    rows=[];counts={'enumerated':0,'energy_passed':0};by_family={};complete=True
    # Convex hull of two independently derived envelopes. Mix parameter is generated, not fitted to a target formula.
    for j in range(m+1):
        theta=Q(j,m);shape=add(scale(uniform,1-theta),scale(conditional,theta))
        for i in range(1,task['max_scale_numerator']+1):
            if counts['enumerated']>=budget or time.monotonic()>deadline:complete=False;break
            counts['enumerated']+=1;A=Q(i,den);c=scale(shape,A);H=energy_bound(c,A,root)
            if H>1-margin:continue
            counts['energy_passed']+=1
            fprime=Q(1,2)+polyval(derivative(c),s)
            dip=A*s*(s-root)**2/fprime
            # F'(S)>0 throughout by the certified energy bound.
            key=(dip,-H,-theta,A)
            row={'a':str(A),'theta':str(theta),'coefficients':list(map(str,c)), 'root':str(root),'energy_lower':str(1-H),'dip_c2_at_r_over_3':str(dip)}
            rows.append((key,row));fam='uniform_quadratic' if j==0 else 'conditional_quartic' if j==m else 'mixed_envelope'
            if fam not in by_family or key>by_family[fam][0]:by_family[fam]=(key,row)
        if not complete:break
    out={'complete':complete,'counts':counts,'best_by_family':{k:v[1] for k,v in by_family.items()}}
    if complete and rows:out['selected']=max(rows,key=lambda x:x[0])[1]
    return out

def hess(bg,A,c,root):
    x,y=bg;X=x@eta@x;Y=y@eta@y;Z=x@eta@y;S=X+Y;D=X*Y-Z*Z
    gx=np.r_[2*eta@x,np.zeros(4)];gy=np.r_[np.zeros(4),2*eta@y];gz=np.r_[eta@y,eta@x];gs=gx+gy
    gd=Y*gx+X*gy-2*Z*gz
    hd=Y*HX+X*HY-2*Z*HZ+np.outer(gx,gy)+np.outer(gy,gx)-2*np.outer(gz,gz)
    g=S-root
    fp=.5+polyval(derivative(c),S);fpp=polyval(derivative(derivative(c)),S)
    return fp*HS+fpp*np.outer(gs,gs)-A*(g*g*hd+D*(2*np.outer(gs,gs)+2*g*HS)+2*g*(np.outer(gd,gs)+np.outer(gs,gd)))

def panel(task,models,deadline):
    rng=np.random.default_rng(task['seed']);n=task['background_count'];dirs=task['directions_per_background']
    bg=rng.normal(size=(n,8));bg/=np.linalg.norm(bg,axis=1)[:,None];bg*=rng.uniform(0,1,size=(n,1))**(1/8);bg[::4]/=np.linalg.norm(bg[::4],axis=1)[:,None]
    controls=np.array([[.5,0,0,0,0,1/16,0,0],[.5,0,0,0,.5,0,0,0],[0,1/np.sqrt(2),0,0,0,0,1/np.sqrt(2),0],[0]*8]);bg=np.concatenate([controls,bg]).reshape(-1,2,4)
    ds=rng.normal(size=(len(bg),dirs,3));ds/=np.linalg.norm(ds,axis=2)[:,:,None];ds[:,0]=[1,0,0]
    results={};space=[1,2,3,5,6,7];tm=[0,4]
    for name,model in models.items():
        A=float(Q(model['a']));c=list(map(lambda x:float(Q(x)),model['coefficients']));root=float(Q(model['root']))
        row={'backgrounds':0,'positive_energy':0,'directions':0,'causal_real':0,'min_energy':float('inf'),'max_speed':0.,'min_null':float('inf')}
        for i,BG in enumerate(bg):
            if time.monotonic()>deadline:break
            H=hess(BG,A,c,root);en=min(np.linalg.eigvalsh(H[np.ix_(tm,tm)])[0],np.linalg.eigvalsh(-H[np.ix_(space,space)])[0]);row['backgrounds']+=1;row['positive_energy']+=int(en>1e-9);row['min_energy']=min(row['min_energy'],float(en))
            for d in ds[i]:
                K,B,G=direction_blocks(H,d);row['directions']+=1
                v=np.linalg.eigvals(np.block([[np.zeros((2,2)),np.eye(2)],[np.linalg.solve(K,G),np.linalg.solve(K,B)]]))
                null=min(np.linalg.eigvalsh(K-B-G)[0],np.linalg.eigvalsh(K+B-G)[0]);speed=max(abs(v.real));row['min_null']=min(row['min_null'],float(null));row['max_speed']=max(row['max_speed'],float(speed));row['causal_real']+=int(en>1e-9 and max(abs(v.imag))<1e-9 and speed<=1+1e-9 and null>=-1e-9)
                if i==0:row['old_witness_speed']=max(row.get('old_witness_speed',0.),float(speed))
        row['complete']=row['backgrounds']==len(bg);results[name]=row
    return results

def check_task(t):
    assert set(t)=={'schema','goal','previous_result','reference_repair','denominator','max_scale_numerator','mix_denominator','energy_margin','seed','background_count','directions_per_background'}
    assert t['schema']==1 and t['goal']=='retain_reentry_maximize_certified_dip' and t['previous_result']=='results_0_7.json' and t['reference_repair']=='results_0_8.json'
    for key,lo,hi in [('denominator',16,4096),('max_scale_numerator',1,256),('mix_denominator',1,128),('seed',0,2**32-1),('background_count',1,2048),('directions_per_background',1,16)]:assert type(t[key]) is int and lo<=t[key]<=hi
    assert 0<Q(t['energy_margin'])<1

def run(task,budget,seconds):
    check_task(task);deadline=time.monotonic()+seconds
    p=ROOT/task['previous_result'];ref=ROOT/task['reference_repair'];old=json.loads(p.read_text());reference=json.loads(ref.read_text());assert old['status']=='HOMOGENEOUS_CANDIDATE_REFUTED_AS_GLOBAL_SUBLUMINAL';assert reference['status']=='BOUNDED_CLASSICAL_PRINCIPAL_SYMBOL_CERTIFICATE'
    root=Q(old['selected']['root']);assert 0<root<1
    u,v,proof,diagnosis=derive(root)
    result=search(task,root,u,v,budget,deadline);result.update(proof=proof,diagnosis=diagnosis,previous_sha256=sha(p),reference_sha256=sha(ref),uniform_shape=list(map(str,u)),conditional_shape=list(map(str,v)))
    if not result['complete'] or 'selected' not in result:result['status']='UNKNOWN';return result
    rsel=reference['selected'];baseline={'a':rsel['a'],'root':rsel['r'],'coefficients':['0','0',rsel['e']]}
    selected=result['selected'];result['reference_dip']=rsel['dip_at_r_over_3_c2'];result['dip_ratio']=str(Q(selected['dip_c2_at_r_over_3'])/Q(result['reference_dip']))
    c=list(map(Q,selected['coefficients']));A=Q(selected['a']);s=root
    fp=Q(1,2)+polyval(derivative(c),s);fpp=polyval(derivative(derivative(c)),s);result['homogeneous_at_reentry']={'transverse_c2':'1','parallel_c2':str(fp/(fp+2*s*fpp))}
    # An alternative relaxation is generated by truncating f(S) to f(0).
    # L=S/2-a0 D: Q=diag(0,a0), energy >=1-3a0, but no positive reentry.
    a0=-Q(old['selected']['f'][0]);lower=1-3*a0
    result['alternative_relaxation']={'action':'S/2-a0*D','a0':str(a0),'energy_lower':str(lower),'null_psd':a0>=0,'homogeneous_invisibility':True,'positive_reentry':False,'status':'CERTIFIED_OTHER_GOAL' if a0>0 and lower>=Q(task['energy_margin']) else 'UNKNOWN'}
    result['panel']=panel(task,{'reference_0_8':baseline,'synthesized_0_9':selected},deadline)
    result['status']='BOUNDED_CLASSICAL_SYNTHESIS_CERTIFICATE' if all(x['complete'] and x['directions']==x['causal_real'] for x in result['panel'].values()) else 'PANEL_INCOMPLETE_OR_FAILED'
    return result

def main():
    p=argparse.ArgumentParser();p.add_argument('task');p.add_argument('--budget',type=int,default=5000);p.add_argument('--seconds',type=float,default=30);p.add_argument('--audit');args=p.parse_args();assert 0<args.seconds<=600 and 1<=args.budget<=100000
    task=json.loads(Path(args.task).read_text());res=run(task,args.budget,args.seconds);res.update(task_sha256=sha(args.task),source_sha256=sha(__file__))
    if args.audit:
        ok=res==json.loads(Path(args.audit).read_text());print(json.dumps({'status':'VERIFIED_REPLAY' if ok else 'REJECTED_REPLAY'}));return 0 if ok else 1
    print(json.dumps(res,indent=2));return 0
if __name__=='__main__':raise SystemExit(main())

"""Independent rational audit for 0.9. Uses only Fraction/stdlib and 0.8's
independent truncated-jet arithmetic, never the synthesis engine/SymPy/NumPy.
Checks grid optimality, algebraic envelope, exact sample controls, and negatives.
Analytic norm and characteristic bounds are documented mathematical proofs.
"""
from fractions import Fraction as Q
from pathlib import Path
import copy,hashlib,json,random,sys
from audit_repair import Jet,variable,block,quadratic,diagshift,pd,psd2,null_vectors,dot,lorentz
ROOT=Path(__file__).resolve().parent

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def H(bg,c,a,r,constant=False):
    j=[variable(Q(v),i) for i,v in enumerate(bg)];u,v=j[:4],j[4:];sg=[1,-1,-1,-1]
    X=sum(s*x*x for s,x in zip(sg,u));Y=sum(s*x*x for s,x in zip(sg,v));Z=sum(s*x*y for s,x,y in zip(sg,u,v));S=X+Y;D=X*Y-Z**2
    L=S*Q(1,2)+sum(x*S**i for i,x in enumerate(c) if x)-a*D*(1 if constant else (S-r)**2)
    return [[L.h(i,k) for k in range(8)] for i in range(8)]

def grid(t,r):
    M=t['mix_denominator'];n=t['denominator'];A=t['max_scale_numerator'];margin=Q(t['energy_margin']);s=r/3
    p=(3+r)**2/4;v=(3+r*r)/4; # conditional envelope integrated twice
    opts=[];num=0
    for j in range(M+1):
        mix=Q(j,M)
        for i in range(1,A+1):
            a=Q(i,n);c2=a*(p*(1-mix)+v*mix);c3=-a*mix*r/2;c4=a*mix/4
            bound=12*abs(c2)+30*abs(c3)+56*abs(c4)+a*(14+15*r+3*r*r)
            if bound>1-margin:continue
            num+=1;fp=Q(1,2)+2*c2*s+3*c3*s*s+4*c4*s**3;dip=a*s*(s-r)**2/fp
            opts.append(((dip,-bound,-mix,a),(a,mix,[Q(0),Q(0),c2,c3,c4],1-bound,dip)))
    return num,max(opts)[1]

def verify(t,res,taskhash,controls=True):
    assert res['task_sha256']==taskhash and res['source_sha256']==sha(ROOT/'synthesize.py')
    prev=ROOT/'results_0_7.json';ref=ROOT/'results_0_8.json';old=json.loads(prev.read_text());base=json.loads(ref.read_text());assert res['previous_sha256']==sha(prev) and res['reference_sha256']==sha(ref)
    r=Q(old['selected']['root']);assert 0<r<1
    assert res['status']=='BOUNDED_CLASSICAL_SYNTHESIS_CERTIFICATE' and res['complete']
    num,(a,mix,c,lower,dip)=grid(t,r);assert res['counts']=={'enumerated':(t['mix_denominator']+1)*t['max_scale_numerator'],'energy_passed':num}
    row=res['selected'];assert (Q(row['a']),Q(row['theta']),list(map(Q,row['coefficients'])),Q(row['energy_lower']),Q(row['dip_c2_at_r_over_3']))==(a,mix,c,lower,dip) and Q(row['root'])==r
    assert Q(res['reference_dip'])==Q(base['selected']['dip_at_r_over_3_c2']) and Q(res['dip_ratio'])==dip/Q(res['reference_dip'])
    # Rational polynomial identity of conditional majorant: (3+r²)/4-3rS/2+3S²/2.
    # F''/2 exactly equals a*((1-mix)*uniform+mix*conditional).
    U=(3+r)**2/4;C=(3+r*r)/4
    assert c[2]==a*((1-mix)*U+mix*C) and 3*c[3]==-3*a*mix*r/2 and 6*c[4]==3*a*mix/2
    fp=Q(1,2)+sum(i*c[i]*r**(i-1) for i in range(1,len(c)));fpp=sum(i*(i-1)*c[i]*r**(i-2) for i in range(2,len(c)))
    assert res['homogeneous_at_reentry']['transverse_c2']=='1' and Q(res['homogeneous_at_reentry']['parallel_c2'])==fp/(fp+2*r*fpp)
    alt=res['alternative_relaxation'];a0=-Q(old['selected']['f'][0]);assert Q(alt['a0'])==a0>0 and Q(alt['energy_lower'])==1-3*a0>=Q(t['energy_margin']) and alt['status']=='CERTIFIED_OTHER_GOAL' and alt['homogeneous_invisibility'] is True and alt['positive_reentry'] is False and alt['null_psd'] is True
    for p in res['panel'].values():assert p['complete'] and p['backgrounds']==p['positive_energy']==t['background_count']+4 and p['directions']==p['causal_real']==p['backgrounds']*t['directions_per_background']
    if not controls:return
    rng=random.Random(902771);pts=[[Q(1,2),0,0,0,0,Q(1,16),0,0],[Q(1,2),0,0,0,Q(1,2),0,0,0],[0,Q(1,2),0,0,0,0,Q(1,2),0],[0]*8]
    while len(pts)<132:
        q=[Q(rng.randint(-10,10),20) for _ in range(8)]
        if sum(x*x for x in q)<=1:pts.append(q)
    checks=0;altchecks=0
    for bg in pts:
        h=H(bg,c,a,r);ha=H(bg,[],a0,r,True)
        for matrix,m in [(h,lower),(ha,1-3*a0)]:
            assert pd(diagshift(block(matrix,[0,4]),m-Q(1,10**8)))
            assert pd(diagshift(block(matrix,[1,2,3,5,6,7],-1),m-Q(1,10**8)))
        # Independently check scalar Gram discriminant and conditional envelope gap.
        u,v=bg[:4],bg[4:];X,Y,Z=lorentz(u,u),lorentz(v,v),lorentz(u,v);s=X+Y
        g=1-(X-Y)**2-4*Z*Z;assert g>=0
        W=3*X*Y+2*Y*Y-2*r*Y+3*Z*Z;env=C+Q(3,2)*s*s-Q(3,2)*r*s
        assert env-W==Q(3,4)*g+4*(Y-(3*s-r)/4)**2>=0
        assert U>=env
        for _ in range(3):
            p,q=[Q(rng.randint(-5,5),5) for _ in range(2)];den=1+p*p+q*q;n=[(1-p*p-q*q)/den,2*p/den,2*q/den];assert dot(n,n)==1
            for sign in [-1,1]:
                vs=null_vectors(n,sign);N=quadratic(h,vs);assert psd2(N);checks+=1
                assert psd2(quadratic(ha,vs));altchecks+=1
                # Independent chain-rule formula using null amplitudes.
                p0=lorentz(u,[Q(1),*(sign*x for x in n)]);q0=lorentz(v,[Q(1),*(sign*x for x in n)])
                ds=[2*p0,2*q0];dd=[2*(Y*p0-Z*q0),2*(X*q0-Z*p0)];w=[-q0,p0]
                f=-a*(s-r)**2;f1=-2*a*(s-r);f2=-2*a;fpp=sum(i*(i-1)*c[i]*s**(i-2) for i in range(2,len(c)))
                D=X*Y-Z*Z
                predicted=[[(fpp+D*f2)*ds[i]*ds[j]+f1*(ds[i]*dd[j]+dd[i]*ds[j])-2*f*w[i]*w[j] for j in range(2)] for i in range(2)]
                assert N==predicted
    # Original exact witness with positive kinetic/spatial forms and indefinite null Hessian.
    oldbg=pts[0];oldH=H(oldbg,[],Q(1),r);assert pd(block(oldH,[0,4])) and pd(block(oldH,[1,2,3,5,6,7],-1));assert not psd2(quadratic(oldH,null_vectors([Q(1),0,0],-1)))
    # Reentry at S=1/2 for both fields' equal temporal gradients; exact transverse equality and parallel speed.
    assert r==Q(1,2);h=H(pts[1],c,a,r);ha=H(pts[1],[],a0,r,True);K=block(h,[0,4]);G=block(h,[1,5],-1);v=[Q(1),Q(-1)];u=[Q(1),Q(1)]
    assert quadratic(K,[v])==quadratic(G,[v]);assert quadratic(G,[u])[0][0]/quadratic(K,[u])[0][0]==Q(res['homogeneous_at_reentry']['parallel_c2'])
    assert quadratic(block(ha,[1,5],-1),[v])[0][0]<quadratic(block(ha,[0,4]),[v])[0][0]
    return {'status':'VERIFIED_EXACT_GRID_ENVELOPE_AND_RATIONAL_CONTROLS','grid':res['counts']['enumerated'],'accepted':num,'exact_backgrounds_per_model':len(pts),'exact_null_checks_repaired':checks,'exact_null_checks_other_goal':altchecks,'old_witness_reproduced':True,'exact_reentry':True,'numeric_panel_independently_certified':False}

def main():
    if not __debug__:raise RuntimeError('assertions required')
    task,res=map(Path,sys.argv[1:3]);t=json.loads(task.read_text());result=json.loads(res.read_text());th=sha(task);out=verify(t,result,th);rejected=0
    for path,val in [(('selected','a'),'0'),(('selected','theta'),'0'),(('selected','coefficients'),['0','0','0','0','0']),(('selected','energy_lower'),'1'),(('dip_ratio',),'100'),(('alternative_relaxation','positive_reentry'),True),(('counts','energy_passed'),0),(('source_sha256',),'forged')]:
        bad=copy.deepcopy(result);x=bad
        for k in path[:-1]:x=x[k]
        x[path[-1]]=val
        try:verify(t,bad,th,False)
        except (AssertionError,ValueError,KeyError):rejected+=1
        else:raise AssertionError('forged result accepted')
    out['forgeries_rejected']=rejected;print(json.dumps(out,indent=2))
if __name__=='__main__':main()

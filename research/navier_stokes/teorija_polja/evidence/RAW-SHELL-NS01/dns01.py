"""Two fixed solenoidal inputs. Full periodic rotational Galerkin RK4, no closure."""
import argparse, math
import numpy as np
from shell01 import Grid, summary, dump, check, radial

def field(g,seed):
    # Identical real conjugate mode pairs on every grid, no n-dependent randomness.
    rng=np.random.default_rng(seed)
    v=np.zeros(g.k.shape,dtype=complex)
    for count,lo,hi,fraction in [(18,1,10,.73),(12,26,44,.01),(24,87,104,.26)]:
        w=np.zeros_like(v)
        modes=[(i,j,k) for k in range(1,11) for i in range(-10,11) for j in range(-10,11)
               if lo<=i*i+j*j+k*k<=hi]
        for idx in rng.choice(len(modes),count,replace=False):
            i,j,k=modes[idx]
            w[:,i,j,k]=rng.standard_normal(3)+1j*rng.standard_normal(3)
        w=g.proj(w)
        v+=math.sqrt(fraction/g.shell(w,w).sum())*w
    return (.55 if seed==6601 else .85)*v

def simulate(seed,nu,n,steps,scale=1.):
    g=Grid(n)
    v=field(g,seed)*scale
    dt=.625/steps
    rr=[]
    def rhs(a):return g.nonlin(a)-nu*g.x*a
    for j in range(steps+1):
        r=g.evaluate(v,nu,[8],alternate=j in (0,steps//2,steps))[0]
        if rr:assert r['E']<=rr[-1]['E']+1e-12
        if not j:check(r['E'],(.55 if seed==6601 else .85)**2*scale**2/2)
        r.update(tag=f's{seed}-n{n}-m{steps}'+('' if scale==1 else '-weak'),t=j*dt,dt=dt,n=n,seed=seed,scale=scale)
        rr.append(r)
        if j==steps:break
        k1=rhs(v)
        k2=rhs(v+dt*k1/2)
        k3=rhs(v+dt*k2/2)
        k4=rhs(v+dt*k3)
        v+=dt*(k1+2*k2+2*k3+k4)/6
    assert np.max(abs(v-g.proj(v)))<1e-11
    print('FRESH',seed,n,steps,rr[-1]['E'],summary(rr)[0]['full'],flush=True)
    return rr

def compare(a,b):
    # Compare only at matching times, including the full-window integral at T.
    assert (len(b)-1)%(len(a)-1)==0
    z=b[::(len(b)-1)//(len(a)-1)]
    assert [r['t'] for r in a]==[r['t'] for r in z]
    def endpoint(rr):
        s=summary(rr)[0]
        return s['full_values'][-1]['normalized_signed'] if s['full'] and s['full_values'][-1]['end']==rr[-1]['t'] else None
    x,y=endpoint(a),endpoint(b)
    return dict(a=a[0]['tag'],b=b[0]['tag'],
            max_abs={key:max(abs(r[key]-s[key]) for r,s in zip(a,z))
                     for key in ('E','Z','Jb','f','r','rdot','cost')},
            integral_end=[x,y],delta_end=abs(x-y) if x is not None and y is not None else None)

def controls():
    # A single shell has zero self-transfer in the shear test.
    g=Grid(36)
    for a in (0.,1.):
        v=np.zeros(g.k.shape,complex)
        v[0,0,0,10]=a
        r=g.evaluate(v,.04,[8],True)[0]
        check(r['Jb'],0.)
        check(r['cost'],0.)
        assert r['rdot']<=0 and r['margin']>=-1e-14
    # Deliberately increasing vs decreasing radial growth. Surrogate data only.
    x=np.arange(200,dtype=float)
    E=np.zeros_like(x)
    E[[36,81,144]]=1.
    for sign in (-1,1):
        T=2*E*sign*x
        r=radial(E,T,T,x,8,.04)
        if sign<0:check(r['cost'],0.)
        else:assert r['cost']>0.
    # Same energy spectrum and opposite instantaneous transfer under sign reversal.
    v=field(g,6601)
    p,q=[g.evaluate(a,.04,[8])[0] for a in (v,-v)]
    check(p['Jb'],-q['Jb'])
    check(p['Z'],q['Z'])
    assert abs(p['Jb'])>1e-10
    return [p['Jb'],q['Jb']]

def main():
    a=argparse.ArgumentParser()
    a.add_argument('--out',required=True)
    args=a.parse_args()
    pair=controls()
    rows=[]
    pairs=[]
    for seed,nu in [(6601,.04),(6602,.03)]:
        runs=[simulate(seed,nu,n,m) for n,m in ((36,50),(48,50),(60,50),(48,100))]
        for r in runs:rows.extend(r)
        for i,j in [(0,1),(1,2),(1,3)]:pairs.append(compare(runs[i],runs[j]))
    assert len(rows)==508
    dump(args.out,dict(scope='periodic Galerkin, two fixed inputs, eight short integrations; no R3 inference',
         global_R3='OPEN',control_Jb=pair,rows=rows,summary=summary(rows),pairs=pairs))
    print('FRESH_NS01',len(rows),max(x['defect'] for x in rows),min(x['margin'] for x in rows),flush=True)

if __name__=='__main__':main()

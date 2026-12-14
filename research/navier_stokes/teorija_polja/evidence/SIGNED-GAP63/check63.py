"""SIGNED-GAP63: exact radial algebra and optional frozen FT31-J snapshot audit.
No new DNS, no universal high-only source bound or proof admission.
"""
from fractions import Fraction as F
from random import Random
import argparse, hashlib, io, json, math, zipfile
from pathlib import Path
RHO=F(1,16); D0=F(31,32); D1=2*(1+3*RHO)
HASH={
 'n96':'d34b613ff4855ad58b10a9323a3cbbfb06b29cee5a9e1584f98a1a5a88bff7ff',
 'n96fine':'2cf7e60e422af8440f44324308bc4d80a535d0bd2abcbf2ab302da74fc8634be',
 'n128fine':'bf51f89b014e320c423e9264eff5f1b9de6e3f84d9f525f280a554a5ce9a2bb1'}
def clip(v): return min(F(1),max(F(0),v))
def weights(x,kind):
    W=clip((x-1)/3)
    U=clip((4*x-1)/3) if kind=='smooth' else F(x>=F(1,4))
    return U,W

def rational():
    rng=Random(631214); counts={'pointwise':0,'mixture':0,'suffix':0,'sharpness':0}; active=0
    for kind in ('smooth','sharp'):
        for _ in range(2500):
            atoms=[]
            for i in range(8):
                x=F(rng.randrange(0,8001),1000); U,W=weights(x,kind)
                if U:
                    h=W/U; g=(x-1-3*h)*(h-RHO)
                    assert 0<=h<=1 and g>=0
                    counts['pointwise']+=2
                    atoms.append((x,h,g,F(rng.randrange(1,50))*U))
            if not atoms:continue
            total=sum(a[3] for a in atoms); mu=[(x,h,g,w/total) for x,h,g,w in atoms]
            q=sum(h*w for x,h,g,w in mu); z=q-RHO
            var=sum((h-q)**2*w for x,h,g,w in mu); gap=sum(g*w for x,h,g,w in mu)
            visc=2*sum(x*(h-RHO)*w for x,h,g,w in mu)
            assert visc==D1*z+6*z*z+6*var+2*gap
            assert gap>=0 and var>=0
            counts['mixture']+=3
            if z>0:
                assert visc>=D1*z+6*var+6*z*z
                assert D1*z>D0*z
                counts['mixture']+=2;active+=1
    # Discrete Abel identity for arbitrary signed old-kernel cell contributions.
    # The analytic continuous identity follows by Fubini, not this regression.
    for _ in range(5000):
        n=rng.randrange(2,20); f=[F(rng.randrange(-40,41),rng.randrange(1,20)) for i in range(n)]
        w=sorted(F(rng.randrange(0,101),100) for i in range(n-1))+[F(1)]
        suffix=[sum(f[i:]) for i in range(n)]; a=[w[0]]+[w[i]-w[i-1] for i in range(1,n)]
        z=sum(x*y for x,y in zip(w,f)); mix=sum(x*y for x,y in zip(a,suffix))
        assert min(a)>=0 and sum(a)==1
        assert z==mix and max(F(0),z)<=max([F(0)]+suffix)
        counts['suffix']+=4
    for eps in (F(1,100),F(1,1000),F(1,10**6)):
        q=RHO+eps;x=1+3*q;U,W=weights(x,'smooth');h=W/U
        assert h==q and (x-1-3*h)*(h-RHO)==0
        assert 2*x==D1+6*eps
        counts['sharpness']+=3
    return {'checks':sum(counts.values()),'breakdown':counts,'positive_mixtures':active,'failures':0}

def audit_saved(root):
    import numpy as np
    from scipy import fft
    rows=[]
    for tag,digest in HASH.items():
        path=root/f'ft31j-{tag}.zip'
        with path.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==digest
        with zipfile.ZipFile(path) as z:
            names=[s for s in z.namelist() if s.endswith('.npz') and '9.10000' in s];assert len(names)==1,(tag,names)
            with np.load(io.BytesIO(z.read(names[0])),allow_pickle=False) as d:
                n=int(d['n']);nu=float(d['nu']);t=float(d['t']);v=d['V']/n**3
        assert abs(t-9.1)<1e-9 and abs(nu-.003)<1e-12
        k=np.array(np.meshgrid(fft.fftfreq(n,1/n),fft.fftfreq(n,1/n),fft.rfftfreq(n,1/n),indexing='ij'))
        x=np.sum(k*k,axis=0); safe=np.where(x>0,x,1);mask=np.max(abs(k),axis=0)<n/3
        wt=np.ones(n//2+1);wt[1:-1]=2
        def inv(a):return fft.irfftn(a,s=(n,n,n),axes=(-3,-2,-1),workers=2)*n**3
        def hat(a):return fft.rfftn(a,axes=(-3,-2,-1),workers=2)/n**3
        def ip(a,b):return float(np.sum((a.conj()*b).real*wt))
        def proj(a):return (a-k*np.sum(k*a,axis=0)/safe)*mask
        assert np.sqrt(max(0,ip(v-proj(v),v-proj(v))))<1e-9
        up=inv(v); om=inv(1j*np.cross(k,v,axisa=0,axisb=0,axisc=0))
        nr=proj(hat(np.cross(up,om,axisa=0,axisb=0,axisc=0)))
        ad=np.zeros_like(up)
        for j in range(3):ad+=up[j]*inv(1j*k[j]*v)
        na=-proj(hat(ad));dv=na-nu*x*v
        defect=np.sqrt(max(0,ip(na-nr,na-nr)))
        assert defect<1e-8
        energy_error=abs(ip(v,dv)+nu*ip(v,x*v));assert energy_error<1e-8
        for K in (8,16,32):
            X=x/K**2; W=np.clip((X-1)/3,0,1)
            for kind in ('smooth','sharp'):
                U=np.clip((4*X-1)/3,0,1) if kind=='smooth' else (X>=.25).astype(float)
                V=W-float(RHO)*U;B=ip(v,U*v)/2;Z=ip(v,V*v)/2
                if B<=0:continue
                h=np.divide(W,U,out=np.zeros_like(U),where=U>0);q=ip(v,W*v)/(2*B)
                var=ip(v,U*(h-q)**2*v)/(2*B);gap=ip(v,U*(X-1-3*h)*(h-float(RHO))*v)/(2*B)
                D=ip(v,x*V*v);J=ip(V*v,na)
                pred=K**2*(float(D1)*Z+6*Z*Z/B+6*B*var+2*B*gap)
                P=ip(V*v,dv)+float(D1)*nu*K**2*Z
                cap=J-6*nu*K**2*(B*var+Z*Z/B)
                scale=max(1.,abs(D),abs(pred)); err=abs(D-pred)
                assert gap>=-1e-12 and err<=1e-10*scale
                assert P<=cap+1e-10*max(1.,abs(P),abs(cap))
                rows.append(dict(tag=tag,n=n,t=t,nu=nu,K=K,kind=kind,B=B,Z=Z,q=q,var=var,gap=gap,J=J,D=D,P_new=P,cap=cap,identity_defect=err,operator_defect=defect,energy_defect=energy_error,active=bool(Z>0)))
        print('GAP63_SNAPSHOT',tag,'rows',len(rows),'operator_defect',defect,flush=True)
    return rows

def main():
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    r=rational();print('GAP63_RATIONAL',json.dumps(r),flush=True)
    c=5000000*math.pi**2/412923
    out={'scope':'exact algebra regression; optional frozen periodic snapshot replay, not window certification or R3 proof','rational':r,'d_old':str(D0),'d_new':str(D1),'threshold_old_approx':3/8*(-math.expm1(-float(D0)))*c,'threshold_new_approx':3/8*(-math.expm1(-float(D1)))*c,'global_R3':'OPEN','uniform_H_K':'OPEN'}
    if a.root:
        out['rows']=audit_saved(a.root);out['snapshot_count']=3
        print('GAP63_FINAL',json.dumps({'rows':len(out['rows']),'active':sum(x['active'] for x in out['rows']),'max_identity_defect':max(x['identity_defect'] for x in out['rows']),'max_operator_defect':max(x['operator_defect'] for x in out['rows'])}),flush=True)
    a.out.write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()

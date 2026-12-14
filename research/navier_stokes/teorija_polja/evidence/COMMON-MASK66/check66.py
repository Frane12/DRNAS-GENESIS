"""COMMON-MASK66: distinguish direct missing-mode effect from changed common field.
No new integration, no R3 claim. Fixed WINDOW65 archive and mask."""
import argparse, hashlib, io, json, math, zipfile
from pathlib import Path
import numpy as np
from scipy import fft
H128='bf51f89b014e320c423e9264eff5f1b9de6e3f84d9f525f280a554a5ce9a2bb1'
H65='b4d309414bff80b316a04d18ab588effb1b6ef10473ced3e0e89b634195c86a7'
TIMES=[round(8.8+i/10,1) for i in range(8)]
RHO=1/16; C=1-RHO
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def close(a,b):
    e=abs(a-b)
    assert e<=1e-10*max(1.,abs(a),abs(b)),(a,b,e)
    return e
def evaluate(v,n,t,nu,base):
    k=np.array(np.meshgrid(fft.fftfreq(n,1/n),fft.fftfreq(n,1/n),fft.rfftfreq(n,1/n),indexing='ij'))
    x=np.sum(k*k,axis=0); rad=np.sqrt(x); safe=np.where(x>0,x,1)
    mask=np.max(abs(k),axis=0)<n/3; common=np.max(abs(k),axis=0)<32
    wt=np.ones(n//2+1);wt[1:-1]=2
    def inv(a):return fft.irfftn(a,s=(n,n,n),axes=(-3,-2,-1),workers=2)*n**3
    def hat(a):return fft.rfftn(a,axes=(-3,-2,-1),workers=2)/n**3
    def ip(a,b):return float(np.sum((a.conj()*b).real*wt))
    def norm(a):return math.sqrt(max(0.,ip(a,a)))
    def proj(a):return (a-k*np.sum(k*a,axis=0)/safe)*mask
    def adv(a,b):
        u=inv(a);out=np.zeros_like(u)
        for j in range(3):out+=u[j]*inv(1j*k[j]*b)
        return -proj(hat(out))
    def rot(a):
        u=inv(a);om=inv(1j*np.cross(k,a,axisa=0,axisb=0,axisc=0))
        return proj(hat(np.cross(u,om,axisa=0,axisb=0,axisc=0)))
    def l1grad(a):return float(np.sum(rad*np.sqrt(np.sum(np.abs(a)**2,axis=0))*wt))
    assert norm(v-proj(v))<1e-9
    rows=[]
    for K in (8,16,32):
        lowmask=x**3<K**4/64
        b=v*(~lowmask); b0=b*common;r=b-b0
        assert norm(r-v*(~common))<1e-12
        X=x/K**2;U=np.clip((4*X-1)/3,0,1);W=np.clip((X-1)/3,0,1);V=W-RHO*U
        w0=(V-C)*b0;wr=(V-C)*r
        N=rot(b);N0=rot(b0);Nr=rot(r);Nc=adv(b0,r)+adv(r,b0)
        operator=norm(N-N0-Nc-Nr);assert operator<1e-8
        j=ip(V*b,N);j0=ip(V*b0,N0)
        L1=ip(wr,N0)+ip(w0,Nc);L2=ip(wr,Nc)+ip(w0,Nr);L3=ip(wr,Nr)
        e=max(close(j,ip(w0+wr,N)),close(j0,ip(w0,N0)),close(j-j0,L1+L2+L3))
        linear_cap=None;quadratic_cap=None
        if K<=16:
            assert norm(wr)<1e-12
            u0=inv(b0);w=inv(w0);A=np.zeros_like(w)
            for i in range(3):
                A+=u0[i]*inv(1j*k[i]*w0)
                for q in range(3):A[i]-=w[q]*inv(1j*k[i]*b0[q])
            ap=proj(hat(A))*(~common)
            e=max(e,close(L1,ip(r,ap)),close(L3,0.))
            linear_cap=norm(r)*norm(ap);quadratic_cap=l1grad(w0)*ip(r,r)
            assert abs(L1)<=linear_cap+1e-10 and abs(L2)<=quadratic_cap+1e-10
        def varcost(a):
            B=ip(a,U*a)/2
            q=ip(a,W*a)/(2*B) if B else 0
            h=np.divide(W,U,out=np.zeros_like(U),where=U>0)
            return 6*nu*K*K*ip(a,U*(h-q)**2*a)/2
        f=j-varcost(v);f0=j0-varcost(v*common)
        fine=base['n128fine',t,K];coarse=base['n96fine',t,K]
        e=max(e,close(j,fine['Jb']),close(f,fine['f']))
        pair={}
        for name,full,filtered,old in [('Jb',j,j0,coarse['Jb']),('f',f,f0,coarse['f'])]:
            direct=full-filtered;changed=filtered-old
            e=max(e,close(full-old,direct+changed))
            pair[name]=dict(full=full,common_fine=filtered,coarse=old,direct=direct,common_field_change=changed,total=full-old)
        rows.append(dict(t=t,K=K,pair=pair,L1=L1,L2=L2,L3=L3,linear_cap=linear_cap,quadratic_cap=quadratic_cap,
                         removed_energy=ip(r,r)/2,identity_defect=e,operator_defect=operator))
    return rows
def main():
    a=argparse.ArgumentParser();a.add_argument('--fine',type=Path,required=True);a.add_argument('--audit',type=Path,required=True);a.add_argument('--out',type=Path,required=True);q=a.parse_args()
    assert sha(q.fine)==H128 and sha(q.audit)==H65
    with zipfile.ZipFile(q.audit) as z:
        assert z.testzip() is None
        d=json.loads(z.read('window65.json'))
    base={(r['tag'],r['t'],r['K']):r for r in d['rows']}
    rows=[];seen=[]
    with zipfile.ZipFile(q.fine) as z:
        names=sorted(s for s in z.namelist() if s.endswith('.npz') and any(f'{t:.5f}' in s for t in TIMES))
        assert len(names)==8
        for name in names:
            with np.load(io.BytesIO(z.read(name)),allow_pickle=False) as d:
                n=int(d['n']);nu=float(d['nu']);t=float(d['t']);v=d['V']/n**3
            tt=min(TIMES,key=lambda x:abs(x-t));assert abs(tt-t)<1e-8 and n==128 and abs(nu-.003)<1e-12
            assert tt not in seen;seen.append(tt);rows.extend(evaluate(v,n,tt,nu,base))
            print('MASK66_STATE',tt,len(rows),flush=True)
    assert len(rows)==24 and sorted(seen)==TIMES
    groups=[]
    for K in (8,16,32):
        rr=[r for r in rows if r['K']==K]
        for field in ('Jb','f'):
            s=[r['pair'][field] for r in rr]
            groups.append(dict(K=K,field=field,abs_direct=sum(abs(x['direct']) for x in s),abs_common_field_change=sum(abs(x['common_field_change']) for x in s),
                abs_total=sum(abs(x['total']) for x in s),common_sign_flips=sum(x['common_fine']*x['coarse']<0 for x in s),
                full_sign_flips=sum(x['full']*x['coarse']<0 for x in s)))
    out=dict(scope='same-field common-mask replay, T3 spatial means, eight archived snapshots; no new DNS or R3 certification',rows=rows,groups=groups,
        max_identity_defect=max(r['identity_defect'] for r in rows),max_operator_defect=max(r['operator_defect'] for r in rows),global_R3='OPEN')
    q.out.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print('MASK66_FINAL',json.dumps({k:v for k,v in out.items() if k!='rows'}),flush=True)
if __name__=='__main__':main()

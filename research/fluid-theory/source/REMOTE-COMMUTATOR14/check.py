import argparse, hashlib, io, json, zipfile
from pathlib import Path
import numpy as np
from scipy import fft

HASH={'n96':'d34b613ff4855ad58b10a9323a3cbbfb06b29cee5a9e1584f98a1a5a88bff7ff','n96fine':'2cf7e60e422af8440f44324308bc4d80a535d0bd2abcbf2ab302da74fc8634be','n128fine':'bf51f89b014e320c423e9264eff5f1b9de6e3f84d9f525f280a554a5ce9a2bb1'}

def audit(V,n,nu,t,tag):
    k=np.array(np.meshgrid(fft.fftfreq(n,1/n),fft.fftfreq(n,1/n),fft.rfftfreq(n,1/n),indexing='ij'))
    k2=np.sum(k*k,axis=0); rad=np.sqrt(k2); mask=np.max(abs(k),axis=0)<n/3
    wt=np.ones(n//2+1);wt[1:-1]=2
    def Fft(x):return fft.rfftn(x,axes=(-3,-2,-1),workers=2)/n**3
    def inv(x):return fft.irfftn(x,s=(n,n,n),axes=(-3,-2,-1),workers=2)*n**3
    def ip(a,b):return float(np.sum((a.conj()*b).real*wt))
    def norm(a):return max(0.,ip(a,a))**.5
    def cross(a,b):return np.cross(a,b,axisa=0,axisb=0,axisc=0)
    def adv(vp,w):
        ans=np.zeros_like(vp)
        for j in range(3):ans+=vp[j]*inv(1j*k[j]*w)
        return ans
    V=V/n**3
    up=inv(V); curlp=inv(1j*cross(k,V))
    rows=[]
    for m in (8,16,32):
        Q=min(m/2.,m**(2/3))
        a=V*(rad<Q); ap=inv(a); b=V-a
        ca=inv(1j*cross(k,a)); cp=np.clip(rad/m-1,0.,1.); C=V*cp
        R=norm(C); Ubuf=norm(V*(rad>=m-Q)); Uband=norm(V*((rad>=m-Q)&(rad<=2*m+Q)))
        L=float(np.sum(rad*np.sqrt(np.sum(abs(a)**2,axis=0))*wt)); G_a=ip(a,k2*a)
        # Signed remote work from the rotational form (a·∇a cannot reach chi support).
        direct=float(np.mean(np.sum(inv(cp*C)*(cross(ap,curlp)+cross(up-ap,ca)),axis=0)))
        # Independent advective decomposition, without a pressure term (test field is solenoidal).
        ad=adv(ap,V); de=adv(up,a); ac=adv(ap,C)
        co=(Fft(ad)*cp-Fft(ac))*mask; dh=Fft(de)*cp*mask
        tr=-ip(C,co); df=-ip(C,dh); split=tr+df
        cb=(2+Q/m)*L*Uband; db=L*Ubuf
        cap=R*(cb+db)
        # All modal operations obey exact Galerkin cutoff for the weighted inner product.
        rows.append(dict(tag=tag,n=n,nu=nu,t=t,m=m,Q=Q,R=R,Ubuf=Ubuf,Uband=Uband,L=L,G_a=G_a,Jremote=direct,Jcomm=tr,Jdef=df,identity_defect=abs(direct-split),comm_norm=norm(co),comm_cap=cb,deform_norm=norm(dh),deform_cap=db,work_cap=cap,utilization=abs(direct)/cap if cap else 0.,transport_skew=abs(float(np.mean(np.sum(inv(C)*ac,axis=0)))),passed=bool(abs(direct)<=cap+1e-10 and norm(co)<=cb+1e-10 and norm(dh)<=db+1e-10 and abs(direct-split)<1e-10)))
    return rows

def main():
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,default=Path('/mnt/data'));p.add_argument('--out',type=Path,default=Path(__file__).with_name('result.json'));p.add_argument('--tag',choices=tuple(HASH));p.add_argument('--single',action='store_true');args=p.parse_args()
    rows=[]
    for tag,digest in HASH.items():
        if args.tag and args.tag!=tag:continue
        path=args.root/f'ft31j-{tag}.zip'
        with path.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==digest
        with zipfile.ZipFile(path) as z:
            names=sorted(s for s in z.namelist() if s.endswith('.npz'));assert len(names)==8
            if args.single:names=[s for s in names if '9.10000' in s]
            for name in names:
                with np.load(io.BytesIO(z.read(name)),allow_pickle=False) as d:
                    V=d['V'];n=int(d['n']);nu=float(d['nu']);t=float(d['t'])
                rows.extend(audit(V,n,nu,t,tag));args.out.write_text(json.dumps({'scope':'periodic saved Galerkin snapshots only; normalized averages','hashes':HASH,'rows':rows},indent=2)+'\n')
                print(tag,t,'complete',len(rows),flush=True)
    assert all(r['passed'] for r in rows)
    print('MAX',max(r['identity_defect'] for r in rows),'UTIL',max(r['utilization'] for r in rows),'COUNT',len(rows),flush=True)
if __name__=='__main__':main()

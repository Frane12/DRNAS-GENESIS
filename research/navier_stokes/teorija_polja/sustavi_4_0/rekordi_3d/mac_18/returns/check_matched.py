"""Aligned full-velocity H^s and high budget, using the existing MAC Fourier solver."""
import sys,json,hashlib,zipfile
from pathlib import Path
import numpy as np
from scipy import fft
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'mobile64'))
from forecast import MAC,ip

times=[0.,2.08,3.765,3.9265,4.]
configs=[(64,1),(96,1),(96,2),(128,1)]

def coords(n):
    k=np.rint(np.fft.fftfreq(n)*n)
    z,y,x=np.meshgrid(k,k,np.arange(n//2+1),indexing='ij',sparse=True)
    return x,y,z

def high_split(u,n):
    g=MAC(n,.004)
    rad2=sum(k*k for k in coords(n))
    low=fft.irfftn(fft.rfftn(u,axes=g.axes)*(rad2<256),axes=g.axes,s=u.shape[1:])
    h=u-low
    Lu,Lh=g.Lh(u),g.Lh(h)
    N=g.advect(u,u)
    f=N-g.nu*Lu
    Lf=g.Lh(f)
    j=g.advect(u,f)+g.advect(f,u)-g.nu*Lf
    LL=ip(Lh,g.advect(low,low))
    HH=ip(Lh,g.advect(h,h))
    mixed=ip(Lh,g.advect(low,h)+g.advect(h,low))
    total=ip(Lh,N)
    DH=g.nu*ip(Lh,Lh)
    div=sum((v-np.roll(v,1,-1-i))/g.h for i,v in enumerate(u))
    return dict(E=ip(u,u)/2,Z=ip(Lu,u)/2,Y=ip(Lu,f),D=g.nu*ip(Lu,Lu),Yp=ip(Lf,f)+ip(Lu,j),
                LL=LL,mixed=mixed,HH=HH,DH=DH,self_net=HH-DH,net=total-DH,
                residual=LL+HH+mixed-total,energy_N=ip(u,N),max_div=abs(div).max())

def align(u,n):
    k=coords(n)
    r2=sum(v*v for v in k)
    nyq=(abs(k[0])==n/2)|(abs(k[1])==n/2)|(abs(k[2])==n/2)
    a=fft.rfftn(u,axes=(-3,-2,-1),norm='forward')
    for i in range(3):
        a[i]*=np.exp(-1j*np.pi*(sum(k)+k[i])/n)
    weight=(1+r2)**2*np.where((k[0]==0)|(k[0]==n/2),1,2)
    omitted=np.sqrt(np.sum((weight*nyq)*np.sum(abs(a)**2,axis=0)))
    a[:,nyq]=0
    return a,omitted

def discrepancy(coarse,fine):
    c,c_omit=coarse
    f,f_omit=fine
    n,m=c.shape[1],f.shape[1]
    ix=np.rint(np.fft.fftfreq(n)*n).astype(int)%m
    gap=-f.copy()
    gap[:,ix[:,None],ix[None,:],:n//2+1]+=c
    k=coords(m)
    r2=sum(v*v for v in k)
    w=np.where((k[0]==0)|(k[0]==m/2),1,2)
    d=np.sum(abs(gap)**2,axis=0)*w
    base=np.sum(abs(f)**2,axis=0)*w
    ans={f'H{j}':np.sqrt(np.sum(d*(1+r2)**j)/np.sum(base*(1+r2)**j)) for j in range(3)}
    wd=d*(1+r2)**2
    ans.update(omitted_coarse_H2=c_omit,omitted_fine_H2=f_omit,
               high8_fraction_H2_squared=np.sum(wd[r2>=64])/np.sum(wd) if wd.sum() else None)
    return ans

def main(root):
    packed=root/'DRNAS_Codex_globalni_mehanizam_po_klasama/audit_drnas_input'
    assert hashlib.sha256((root/'full96.zip').read_bytes()).hexdigest()=='016041913ac6183536484d943d64e68501174004ad27b2c6fc72817dd4d15385'
    with zipfile.ZipFile(root/'full96.zip') as f:
        for k in ['lab/field_r0_initial.f32','lab/field_r1_hit.f32','lab/field_r2_hit.f32','state.f32','lab/band_dynamics.csv']:
            assert f.read(k)==(packed/k).read_bytes()
    rows=[]
    for i,t in enumerate(times):
        fields={}
        item=dict(t=t)
        for n,d in configs:
            p=root/'returns'/f'm{n}_{d}'
            ref=pd.read_csv(str(p)+'.csv').iloc[i]
            assert abs(ref.t-t)<1.e-12
            u=np.memmap(str(p)+'.bin',mode='r',dtype='float64',offset=24*i*n**3,shape=(3,n,n,n))
            label=f'{n}_{d}'
            fields[label]=align(u,n)
            ledger=high_split(u,n)
            for key in ['E','Z','Y','D']:
                np.testing.assert_allclose(ledger[key],ref[key],atol=2.e-10,rtol=1.e-9)
            assert max(abs(ledger[r]) for r in ['residual','energy_N','max_div'])<1.e-9
            item[label]=ledger
        for a,b in [('64_1','96_1'),('96_1','96_2'),('96_1','128_1')]:
            item[a+'-vs-'+b]=discrepancy(fields[a],fields[b])
        rows.append(item)
        print(t,'H2',*[item[a]['H2'] for a in ('64_1-vs-96_1','96_1-vs-96_2','96_1-vs-128_1')],
              '128',item['128_1']['self_net'],item['128_1']['net'],flush=True)
    Path('matched.json').write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')

if __name__=='__main__':main(Path(sys.argv[1]))

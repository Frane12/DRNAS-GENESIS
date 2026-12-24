"""Independent manufactured shear/TG and seeded random dense replay."""
import tempfile,sys
from pathlib import Path
import numpy as np
from scipy import fft
from archive_signed_sources import run
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'causal_segment7'))
from pressure_square_audit import run as dense
def main():
    with tempfile.TemporaryDirectory() as d:
        d=Path(d);n=12;x=np.arange(n)*2*np.pi/n
        shear=np.zeros((3,n,n,n));shear[0]=np.cos(x)[None,None,:];shear[1]=np.sin(x)[None,None,:]
        tg=np.stack([np.sin(x)[:,None,None]*np.cos(x)[None,:,None]*np.cos(x)[None,None,:],-np.cos(x)[:,None,None]*np.sin(x)[None,:,None]*np.cos(x)[None,None,:],np.zeros((n,n,n))])
        for name,u in [('shear',shear),('tg',tg)]:
            k=fft.fftfreq(n,1/n).round();q=k[:,None,None]**2+k[None,:,None]**2+k[None,None,:]**2
            f=fft.fftn(u,axes=(-3,-2,-1),norm='forward')*(q<=4)
            p=d/(name+'.npz');np.savez(p,u=f,n=n,cut=2,nu=.01,t=0.)
            a=run(p,d);print(name,a['F0prime_direct'],a['F0prime_residual'])
            if name=='shear':
                assert abs(a['F0']-1/48)<1e-12
                assert abs(a['F0prime_direct']+4*.01*a['F0'])<1e-12
                assert abs(a['gram_normprime_half_direct']+2*.01*a['gram_anisotropic_norm2'])<1e-12
                assert abs(a['Pprime_direct'])<1e-12
            else:
                assert abs(a['E']-.125)<1e-12 and abs(a['Z']-.75)<1e-12
                assert abs(a['Pprime_direct']-5/64)<1e-12
        n=16;k=fft.fftfreq(n,1/n).round();kk=np.array(np.broadcast_arrays(k[:,None,None],k[None,:,None],k[None,None,:]));q=np.sum(kk*kk,axis=0)
        f=fft.fftn(np.random.default_rng(42).standard_normal((3,n,n,n)),axes=(-3,-2,-1),norm='forward')*(q<=16)
        f-=kk*np.sum(kk*f,axis=0)*np.divide(1,q,out=np.zeros_like(q),where=q>0)
        p=d/'random.npz';np.savez(p,u=f,n=n,cut=4,nu=.01,t=0.)
        a=run(p,d);b=dense(p,4,26)
        for key in ('P','D','F0','gradient_B0_norm2','F0prime_direct'):
            assert abs(a[key]-b[key])<1e-8*max(1.,abs(b[key]))
        assert abs(a['gradient_half_dot_direct']-b['gradient_half_dot'])<1e-8*max(1.,abs(b['gradient_half_dot']))
        assert abs(a['centroid_residual'])<1e-8*max(1.,abs(a['centroid_kappa_prime_direct']))
        for key,ref in [('mixed_visc_pressure',b['joint_heat_terms']['mixed_visc_pressure']),('transport_comm',b['nonlinear_split']['transport_comm'])]:
            assert abs(a[key]-ref)<1e-8*max(1.,abs(ref))
        # A true rectangular corner-support field, beyond an inscribed spherical radius.
        n=12;k=fft.fftfreq(n,1/n).round();kk=np.array(np.broadcast_arrays(k[:,None,None],k[None,:,None],k[None,None,:]));q=np.sum(kk*kk,axis=0)
        f=fft.fftn(np.random.default_rng(515).standard_normal((3,n,n,n)),axes=(-3,-2,-1),norm='forward')*(np.max(np.abs(kk),axis=0)<=5)
        f-=kk*np.sum(kk*f,axis=0)*np.divide(1,q,out=np.zeros_like(q),where=q>0)
        p=d/'rect.npz';np.savez(p,u=f,n=n,cut=9,nu=.01,t=0.)
        a=run(p,d,rectangular=True,strain_centroid=True);b=run(p,d,strain_centroid=True)
        for key in ('Pprime_direct','F0prime_direct','gram_normprime_half_direct','gradient_half_dot_direct','centroid_kappa_prime_direct','A_direct','A_grad_direct','A_centroid_prime_direct'):
            assert abs(a[key]-b[key])<1e-8*max(1.,abs(b[key]))
    print('PASS independent full signed source test; rectangular versus bounding spherical')
if __name__=='__main__':main()

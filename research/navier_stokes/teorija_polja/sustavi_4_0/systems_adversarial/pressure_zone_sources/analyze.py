#!/usr/bin/env python3
"""Signed pressure-source/receiver attribution on saved native Fourier states only.

The pressure source seen by the native Hessian is q=-Delta p_K, not q0=tr(A^2)
without projection. Native K is preserved. We split q0 into grid masks, project
each masked source using P_K (zero mode omitted by the tracefree Hessian),
and retain q-P_K q0 mismatch as a separate residual. No altered evolution.
"""
import numpy as np
from scipy import fft as sf
from pathlib import Path
import csv, json, re, sys, hashlib

root=Path(sys.argv[1]) if len(sys.argv)>1 else Path('physics_singular_stress/adversarial')
out=Path(sys.argv[2]) if len(sys.argv)>2 else Path('pressure_zone_sources/results.json')
lanes=sys.argv[3:] or ['n80half','n96','n112','n128']
workers=2
rows=[]
def cross(a,b):
    return np.stack([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
def mean(a):return float(np.mean(a))
for rel in lanes:
    p=root/rel
    pm=dict(re.findall(r'^(N|K|nu)=(.+)$',(p/'parameters.txt').read_text(),re.M)); n=int(pm['N']);K=int(pm['K'])
    kz,ky,kx=np.meshgrid(np.fft.fftfreq(n,1/n),np.fft.fftfreq(n,1/n),np.fft.rfftfreq(n,1/n),indexing='ij')
    k=[kx,ky,kz];k2=sum(z*z for z in k); mask=(abs(kx)<=K)&(abs(ky)<=K)&(abs(kz)<=K)&(k2>0)
    fft=lambda a:sf.rfftn(a,axes=(-3,-2,-1),norm='forward',workers=workers)
    inv=lambda a:sf.irfftn(a,s=(n,n,n),axes=(-3,-2,-1),norm='forward',workers=workers)
    pairs=[(i,j,(1 if i==j else 2)) for i in range(3) for j in range(i,3)]
    def multiplier(i,j):
        return (np.divide(k[i]*k[j],k2,out=np.zeros_like(k2),where=k2>0)-(1./3. if i==j else 0.))*mask
    def adjoint(w,R):
        b=np.zeros_like(k2,dtype=complex)
        for i,j,c in pairs:b+=c*multiplier(i,j)*fft(R*w[i]*w[j])
        return inv(b)
    def zone_stats(source, core, psiC, psiO, qres):
        ans=[]
        for name,d in [('core_q_positive',core&(source>=0)),('core_q_negative',core&(source<0)),('outside_q_positive',~core&(source>=0)),('outside_q_negative',~core&(source<0))]:
            s=source*d
            ans.append(dict(source=name,volume_fraction=mean(d),source_mean=mean(s),
                            source_l1=mean(abs(s)),core=mean(s*psiC),outside=mean(s*psiO)))
        ans.append(dict(source='pressure_source_residual',volume_fraction=None,source_mean=mean(qres),
                        source_l1=mean(abs(qres)),core=mean(qres*psiC),outside=mean(qres*psiO)))
        return ans
    idx=np.arange(-K,K+1)%n;ix=np.arange(K+1)
    for m in csv.DictReader(open(p/'fields.csv')):
        if m['file'] not in {'initial.f64','record_1.f64','end.f64'}: continue
        file=p/m['file'];raw=np.fromfile(file,dtype='<f8').reshape((2*K+1,2*K+1,K+1,4,2))
        h=np.zeros((4,n,n,n//2+1),complex)
        h[:,idx[:,None,None],idx[None,:,None],ix[None,None,:]]=(raw[...,0]+1j*raw[...,1]).transpose(3,0,1,2)
        w=inv(1j*cross(k,h[:3]))
        wsq=np.sum(w*w,axis=0);qhat=k2*h[3];q=inv(qhat)
        # q0=tr(A^2) = |S|^2 - |omega|^2/2 on same local grid, before native pressure projection.
        q0=np.zeros_like(q)
        for i,j,c in pairs:
            aij=inv(1j*k[j]*h[i]);aji=aij if j==i else inv(1j*k[i]*h[j])
            q0+=c*aij*aji
        qres=inv(qhat-mask*fft(q0))
        psi=adjoint(w,1.)
        total=mean(q*psi)
        # independent direct contraction from stored p (native pressure, not q0).
        direct=np.zeros_like(q)
        for i,j,c in pairs:direct+=c*w[i]*w[j]*inv(multiplier(i,j)*qhat)
        dsum=mean(direct);iso=mean(q*wsq/3.)
        rec=dict(lane=rel,file=m['file'],t=float(m['t']),N=n,K=K,
                 sha256=hashlib.sha256(file.read_bytes()).hexdigest(),
                 total_pressure_iso=iso,total_pressure_dev=dsum,total_pressure=iso+dsum,
                 dev_adjoint=total,adjoint_error=total-dsum,
                 q_rms=float(np.linalg.norm(q.ravel())/np.sqrt(q.size)),
                 q0_rms=float(np.linalg.norm(q0.ravel())/np.sqrt(q.size)),
                 q_minus_projected_q0_rms=float(np.linalg.norm(qres.ravel())/np.sqrt(q.size)),
                 zones={})
        for label,core in [
          ('half_peak_omega',wsq>=.25*wsq.max()),
          ('top_1pct_volume_omega',wsq>=np.quantile(wsq,.99))]:
            pc=adjoint(w,core);po=psi-pc
            fl=zone_stats(q0,core,pc,po,qres)
            fl_native=zone_stats(q,core,pc,po,np.zeros_like(q))
            dc=mean(direct*core);do=mean(direct*(~core))
            sumc=sum(r['core'] for r in fl);sumo=sum(r['outside'] for r in fl)
            rec['zones'][label]=dict(core_volume_fraction=mean(core),
                core_enstrophy_fraction=mean(wsq*core)/mean(wsq),
                core_iso=mean(q*wsq*core/3), outside_iso=mean(q*wsq*(~core)/3),
                core_dev=dc,outside_dev=do, core_closure=sumc-dc,outside_closure=sumo-do,
                direct_positive=mean(np.maximum(direct,0)),direct_negative=mean(np.minimum(direct,0)),
                q0_matrix=fl,projected_q_matrix=fl_native)
        rows.append(rec)
        print(rel,m['file'],'t',rec['t'],'dev',dsum,'iso',iso,'qres',rec['q_minus_projected_q0_rms'],'err',rec['adjoint_error'],flush=True)
        for label,z in rec['zones'].items():
            print('  ',label,'volume',z['core_volume_fraction'],'enstrophy',z['core_enstrophy_fraction'],'recv dev',z['core_dev'],z['outside_dev'],'rows',[(r['source'],r['core'],r['outside']) for r in z['q0_matrix']],'err',z['core_closure'],z['outside_closure'],flush=True)
        out.write_text(json.dumps(rows,indent=2)+'\n')

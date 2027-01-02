"""Initial completeness is a separate gate; no hidden input tail silently discarded."""
import json,numpy as np
from scipy.special import erfc,gammaincc
from adaptive3 import grid,modes,EPS
def gate(a,K,proposed,complete=True,cap=None):
 if not complete:return dict(status='UNKNOWN_INPUT',reason='original spectral tail not bounded')
 k=np.array(np.broadcast_arrays(*[np.arange(-j,j+1).reshape([1]*i+[-1]+[1]*(2-i)) for i,j in enumerate(K)]));q=np.sum(k*k,axis=0);proposed=np.array(proposed)
 missing=np.any(abs(k)>proposed[:,None,None,None],axis=0)
 energy=np.sum(abs(a)**2,axis=0)
 E=.5*np.sum(energy[missing]);Z=.5*np.sum((q*energy)[missing]);P=.5*np.sum((q*q*energy)[missing])
 axes=[i for i in range(3) if np.any((energy>0)&(abs(k[i])>proposed[i]))]
 cut=[int(max(proposed[i],np.max(abs(k[i][energy>0]),initial=0))) for i in range(3)]
 status='PASS_INPUT' if not axes else 'REFINE_INPUT'
 if cap is not None and max(cut)>cap:status='UNKNOWN_LIMIT'
 return dict(status=status,needed_K=cut,missing_E=float(E),missing_Z=float(Z),missing_P=float(P),axes=axes)
def check():
 L=10;p=np.array([L,L,L]);r=np.array([1,2,3]);q=r-p
 a=np.array([1.,-1,0])/np.sqrt(2);b=np.array([1.,-2,1])/np.sqrt(6)
 K=(L,L,L);g=grid(K);idx=tuple(r+K)
 U=modes(K,[(tuple(p),a/2),(tuple(q),b/2)])
 V=modes(K,[(tuple(p),b/2),(tuple(q),b/2)])
 RU=g.rhs(U,.001);RV=g.rhs(V,.001)
 ampU=-2*np.imag(RU[(slice(None),)+idx]);ampV=-2*np.imag(RV[(slice(None),)+idx])
 want=-b/(2*np.sqrt(2));tol=1e-12
 assert np.max(abs(ampU-want))<tol and np.max(abs(ampV))<tol
 assert gate(U,K,(3,3,3))['status']==gate(V,K,(3,3,3))['status']=='REFINE_INPUT'
 assert gate(U,K,(3,3,3),cap=8)['status']=='UNKNOWN_LIMIT'
 assert np.max(abs(np.sum(abs(U)**2,0)-np.sum(abs(V)**2,0)))<tol
 # A perfect energy law alone does not establish accuracy: implicit midpoint on heat mode.
 z=4.;u1=(1-z/2)/(1+z/2);energy_ledger=.5*(u1*u1-1)+z*((1+u1)/2)**2
 assert abs(energy_ledger)<1e-15
 # Independent continuum Gaussian spherical tails and torus X^-1 upper bound example.
 sigma=.48; cut=9; a0=.5*sigma**2
 inside=1+2*sum(np.exp(-a0*np.arange(1,cut+1)**2))
 tail1=2*np.sqrt(np.pi)/(2*np.sqrt(a0))*erfc(np.sqrt(a0)*cut)
 total_upper=inside+tail1
 # ||P_k d||<=1 and 1/|k|<=1 outside: conservative unit-amplitude Wiener tail
 tail_Xminus1=max(0.,total_upper**3-inside**3)
 out=dict(status='PASS',hidden={'coarse_K':[3,3,3],'U_gate':gate(U,K,(3,3,3)),'V_gate':gate(V,K,(3,3,3)),'cap8':gate(U,K,(3,3,3),cap=8),'U_EZP':g.mags(U),'V_EZP':g.mags(V),'U_resolved_sine':ampU.tolist(),'V_resolved_sine':ampV.tolist(),'expected':want.tolist(),'U_error':float(np.max(abs(ampU-want)))},midpoint={'z':z,'midpoint':u1,'exact':float(np.exp(-z)),'energy_ledger':energy_ledger},gaussian={'sigma':sigma,'K':cut,'R3_spherical_fractions':[float(gammaincc(m+1.5,sigma**2*cut**2)) for m in range(3)],'torus_unit_amp_Xminus1_tail_upper':tail_Xminus1,'scope':'continuum spherical Gaussian formula and separate torus lattice bound; finite projected test uses exact supplied coefficients'})
 json.dump(out,open('initial_gate.json','w'),indent=2);print(json.dumps(out,indent=2))
if __name__=='__main__':check()

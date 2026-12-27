"""Full polynomial tangent, verified compact anchor; exact signed pressure-square identities.
Filtered cut is explicit, padding n>6*cut resolves all polynomial products.
"""
import numpy as np
from scipy import fft
import argparse,json,hashlib
NU=1e-8
AX=(-3,-2,-1)
def ks(n):
 f=fft.fftfreq(n,1/n).round();r=fft.rfftfreq(n,1/n).round()
 return [f[:,None,None],f[None,:,None],r[None,None,:]]
def cross(x,y):return np.stack([x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0]])
def mean(x):return float(np.mean(x,dtype='d'))
def inner(X,Y):return mean(np.einsum('ijxyz,ijxyz->xyz',X,Y))
def tri(X,Y,Z):return mean(np.einsum('ijxyz,jkxyz,kixyz->xyz',X,Y,Z))
def vecquad(x,A,y):return np.einsum('ixyz,ijxyz,jxyz->xyz',x,A,y)
def projection(U,k,q):
 d=sum(x*y for x,y in zip(U,k)); inv=np.divide(1,q,out=np.zeros_like(q),where=q>0)
 return np.stack([x-y*d*inv for x,y in zip(U,k)])
def eng(U,V,n,fac=1):
 w=np.ones(n//2+1);w[1:-1]=2
 return float(sum(np.sum(w[None,None,:]*fac*(x.conj()*y).real,dtype='d') for x,y in zip(U,V)))
def run(path,cut,n):
 assert n>6*cut
 a=np.load(path);m=int(a['n']);t=float(a['t']);nu=float(a['nu']);old=a['half'] if 'half' in a else a['u'][:,:,:,:m//2+1];k0=ks(m);q0=sum(x*x for x in k0)
 idx=fft.fftfreq(n,1/n).round().astype(int)%m; k=ks(n);q=sum(x*x for x in k);mask=q<=cut*cut
 U=np.stack([x[np.ix_(idx,idx,np.minimum(np.arange(n//2+1),m//2))]*mask for x in old])
 zfull=eng(old,old,m,q0);dfull=nu*eng(old,old,m,q0*q0)
 U=projection(U,k,q)
 iv=lambda x:fft.irfftn(x,s=(n,n,n),axes=AX,norm='forward',workers=2)
 fw=lambda x:fft.rfftn(x,axes=AX,norm='forward',workers=2)
 v=iv(U)
 A=np.stack([np.stack([iv(1j*k[j]*U[i]) for j in range(3)]) for i in range(3)])
 S=.5*(A+A.swapaxes(0,1))
 om=np.stack([A[2,1]-A[1,2],A[0,2]-A[2,0],A[1,0]-A[0,1]])
 g=np.sum(om**2,axis=0);qsrc=np.einsum('ijxyz,jixyz->xyz',A,A);ss=np.einsum('ijxyz,ijxyz->xyz',S,S)
 invq=np.divide(1,q,out=np.zeros_like(q),where=q>0);ph=fw(qsrc)*invq
 K=np.stack([np.stack([iv(-k[i]*k[j]*ph) for j in range(3)]) for i in range(3)])
 S2=np.einsum('ijxyz,jkxyz->ikxyz',S,S);trS3=np.einsum('ijxyz,ijxyz->xyz',S2,S)
 def s3inner(X):return .5*mean(ss*np.einsum('ijxyz,ijxyz->xyz',S,X))+mean((trS3/3)*sum(X[j,j] for j in range(3)))
 B0=K+S2
 trB0=sum(B0[j,j] for j in range(3))
 for j in range(3):B0[j,j]-=g/6
 F0=.5*inner(B0,B0);Qp=1/3*mean(qsrc*qsrc);q2=mean(qsrc*qsrc);g2=mean(g*g);C=inner(K,S2)
 Pp=-mean(vecquad(om,K,om));P=mean(vecquad(om,S,om));D=nu*eng(U,U,n,q*q);Z=eng(U,U,n,q);H=P-D
 w=projection(fw(cross(v,om)),k,q)-nu*q*U
 Qt=np.zeros_like(g)
 for i in range(3):
  for j in range(3):Qt+=2*A[i,j]*iv(1j*k[i]*w[j])
 pth=fw(Qt)*invq
 qdot=2/3*mean(qsrc*Qt)
 cubicA=np.einsum('ijxyz,jkxyz,kixyz->xyz',A,A,A);qcubic=mean(qsrc*cubicA);del A,Qt,w,old
 dp_S2=dp_B0=dp_SK=advB0=dp_GB=advGB=0.
 Tstar_hat=np.zeros_like(ph);gradB0=0.;gradA0=0.;gradCross=0.;grad_adv_direct=0.;grad_adv_strain=0.;Test=np.empty_like(B0)
 for i in range(3):
  for j in range(3):
   b0h=fw(B0[i,j]);gradB0+=eng([b0h],[b0h],n,q);Test[i,j]=iv(q*b0h)
   a0h=fw(S2[i,j]-(ss/3 if i==j else 0));k0h=b0h-a0h;gradA0+=eng([a0h],[a0h],n,q);gradCross+=eng([k0h],[a0h],n,q)
   dB=np.stack([iv(1j*kl*b0h) for kl in k]);grad_adv_direct-=mean(Test[i,j]*np.sum(v*dB,axis=0));grad_adv_strain-=mean(vecquad(dB,S,dB));del dB
   Tstar_hat+=(-k[i]*k[j]*invq)*b0h
 Tstar=iv(Tstar_hat);TstarTest=iv(q*Tstar_hat);TstarA=Tstar-2/3*qsrc
 advq=sum(v[l]*iv(1j*k[l]*fw(qsrc)) for l in range(3))
 for i in range(3):
  for j in range(3):
   d=iv(-k[i]*k[j]*pth)
   adv=sum(v[l]*iv(-1j*k[i]*k[j]*k[l]*ph) for l in range(3));advB0+=mean(B0[i,j]*adv);advGB+=mean(Test[i,j]*adv);d+=adv
   dp_S2+=mean(S2[i,j]*d);dp_B0+=mean(B0[i,j]*d);dp_GB+=mean(Test[i,j]*d);dp_SK+=mean(sum(S[i,l]*K[l,j]+K[i,l]*S[l,j] for l in range(3))*d)
 del pth,ph
 # Full material strain tangent and separately retained individual mixed source terms
 O2=om[:,None]*om[None,:]/4
 for j in range(3):O2[j,j]-=g/4
 lapS=np.stack([np.stack([iv(-.5j*q*(k[j]*U[i]+k[i]*U[j])) for j in range(3)]) for i in range(3)])
 DS=-S2-O2-K+nu*lapS
 direct_F0=dp_B0+2*tri(B0,S,DS)
 # D_t pressure variance exact source
 SKpair=np.einsum('ijxyz,ijxyz->xyz',S,K)
 B_pressure_cubic=-2*mean(Tstar*cubicA);B_pressure_K=-2*mean(Tstar*SKpair)
 B_pressure_nl=B_pressure_cubic+B_pressure_K
 Test_pressure_nl=-2*mean(TstarTest*(cubicA+SKpair));del cubicA
 mix=mix_B_G=mix_B_S=mix_Test_G=mix_Test_S=mix_Apressure=mix_Kstrain=mix_Astrain=pure_strain_exact=pure_strain_lower=0.
 for l in range(3):
  DA=np.stack([np.stack([iv(-k[l]*k[j]*U[i]) for j in range(3)]) for i in range(3)])
  gradtrace=np.einsum('ijxyz,jixyz->xyz',DA,DA)
  mix+=mean(qsrc*gradtrace);mix_B_G+=mean(Tstar*gradtrace);mix_Test_G+=mean(TstarTest*gradtrace);mix_Apressure+=mean(TstarA*gradtrace)
  dS=.5*(DA+DA.swapaxes(0,1));mix_B_S+=tri(B0,dS,dS);mix_Test_S+=tri(Test,dS,dS)
  ds2=np.einsum('ijxyz,ijxyz->xyz',dS,dS);sds=np.einsum('ijxyz,ijxyz->xyz',S,dS)
  mix_Kstrain+=tri(K,dS,dS)+mean(qsrc*ds2/3);mix_Astrain+=tri(S2,dS,dS)-mean(ss*ds2/3)
  pure_strain_exact+=mean(ss*ds2/3+2*sds*sds/3);pure_strain_lower+=mean(ss*ds2/6+2*sds*sds/3)
  del DA,dS,gradtrace,ds2,sds
 gradK0=2/3*eng([fw(qsrc)],[fw(qsrc)],n,q)
 lapom=iv(-q*1j*cross(k,U))
 gd=2*vecquad(om,S,om)+2*nu*np.sum(om*lapom,axis=0)
 V4dot=2*mean(g*gd)
 pressure_tensor=tri(S,K,K)
 Qpprime_reduced=4/3*pressure_tensor-4/3*qcubic-4*nu/3*mix-nu*gradK0
 Cprime=dp_S2+2*tri(K,S,DS)
 Tprime_direct=tri(DS,K,K)+dp_SK
 Tterms=dict(strain_negative=-tri(S2,K,K),rotation_positive=-tri(O2,K,K),pressure_cube=-tri(K,K,K),viscosity=nu*tri(lapS,K,K),material_pressure=dp_SK)
 Tprime_reduced=sum(Tterms.values())
 assert Tterms['strain_negative']<=1e-8 and Tterms['rotation_positive']>=-1e-8
 assert abs(Tprime_direct-Tprime_reduced)<1e-8*max(1,sum(abs(v) for v in Tterms.values()))
 # Sum F'=C'+3/2 Qp'+2∫S³:DS; remove the opposing K² terms algebraically.
 terms=dict(material_pressure_S2=dp_S2,pressure_C_cubic=-2*s3inner(K),pressure_C_rotation=-2*tri(K,S,O2),pressure_C_viscosity=2*nu*tri(K,S,lapS),strain_fourth_derivative=2*s3inner(DS),pressure_variance_cubic=-2*qcubic,pressure_variance_mixed_viscosity=-2*nu*mix,pressure_variance_diffusion=-1.5*nu*gradK0,subtract_vorticity_trace=-V4dot/24)
 reduced_F0=sum(terms.values())
 Bterms=dict(pressure_nl=B_pressure_nl,transport_comm=advB0-mean(Tstar*advq),strain_rotation_pressure_nl=-2*(tri(B0,S,S2)+tri(B0,S,O2)+tri(B0,S,K)),mixed_visc_pressure=-2*nu*mix_B_G,mixed_visc_strain=-2*nu*mix_B_S,joint_diffusion=-nu*gradB0)
 B_F0prime=sum(Bterms.values());assert abs(B_F0prime-direct_F0)<1e-8*max(1,sum(abs(v) for v in Bterms.values()))
 # K0 pressure pairing cancels exactly against its own anticommutator. Keep A0 pressure pairing.
 pA=-2*mean(TstarA*SKpair)-2*(s3inner(K)-mean(ss*SKpair)/3)
 B_nonlin_split=dict(cubic_pressure=B_pressure_cubic,self_deformation=-2*s3inner(B0),rotation=-2*tri(B0,S,O2),joint_pressure_A0=pA,transport_comm=Bterms['transport_comm'])
 B_nonlin_residual=sum(B_nonlin_split.values())-(Bterms['pressure_nl']+Bterms['transport_comm']+Bterms['strain_rotation_pressure_nl'])
 assert abs(B_nonlin_residual)<1e-8*max(1,sum(abs(v) for v in B_nonlin_split.values()))
 Testterms=dict(gradient_pressure_nl=Test_pressure_nl,gradient_transport_comm=advGB-mean(TstarTest*advq),gradient_strain_rotation_pressure=-2*(tri(Test,S,S2)+tri(Test,S,O2)+tri(Test,S,K)),gradient_mixedvisc_pressure=-2*nu*mix_Test_G,gradient_mixedvisc_strain=-2*nu*mix_Test_S,gradient_joint_diffusion=-nu*inner(Test,Test),gradient_strain_transport=grad_adv_strain)
 grad_half_dot=dp_GB+2*tri(Test,S,DS)+grad_adv_direct
 assert abs(grad_adv_direct-grad_adv_strain)<1e-8*max(1,abs(grad_adv_direct),abs(grad_adv_strain))
 assert abs(grad_half_dot-sum(Testterms.values()))<1e-8*max(1,sum(abs(v) for v in Testterms.values()))

 mvisc=Bterms['mixed_visc_pressure']+Bterms['mixed_visc_strain'];remaining_visc=.75*nu*gradB0-mvisc
 remaining_visc_terms=dict(pure_strain=nu*(.75*gradA0+2*mix_Astrain),pure_pressure=nu*(.75*gradK0+4/3*mix),cross_gradient=1.5*nu*gradCross,cross_pressure=2*nu*mix_Apressure,cross_strain=2*nu*mix_Kstrain)
 pure_strain_residual=gradA0+2*mix_Astrain-pure_strain_exact
 assert abs(pure_strain_residual)<1e-8*max(1,pure_strain_exact) and remaining_visc_terms['pure_strain']>=nu*pure_strain_lower-1e-8*max(1,nu*pure_strain_exact)
 assert abs(remaining_visc-sum(remaining_visc_terms.values()))<1e-8*max(1,sum(abs(v) for v in remaining_visc_terms.values()))
 S4terms=dict(self_deformation=-2*s3inner(S2),vorticity_rotation=-2*s3inner(O2),pressure=-2*s3inner(K),viscosity=2*nu*s3inner(lapS))
 assert abs(sum(S4terms.values())-terms['strain_fourth_derivative'])<1e-8*max(1,sum(abs(v) for v in S4terms.values()))
 direct_C_coupled=Cprime+1.5*qdot+2*s3inner(DS)-V4dot/24
 # independently evaluate Betchov-type matrix pairing
 A2_integral=C+inner(K,O2)
 data=dict(path=path,native_n=m,t=t,grid=n,cut=cut,Dretained=D/dfull,Zretained=Z/zfull,Z=Z,H=H,P=P,D=D,pressure_Pprime=Pp,F0=F0,q2=q2,g2=g2,pressure_reconstructed=4*F0-q2-g2/12,pressure_identity_residual=Pp-(4*F0-q2-g2/12),A2_identity_residual=A2_integral+q2/2,trace_identity_max=float(np.max(abs(trB0-g/2))),pressure_variance=Qp,pressure_variance_dot=qdot,pressure_variance_dot_reconstructed=Qpprime_reduced,pressure_variance_residual=qdot-Qpprime_reduced,pressure_tensor=pressure_tensor,pressure_tensor_prime=Tprime_direct,pressure_tensor_prime_terms=Tterms,pressure_tensor_prime_residual=Tprime_direct-Tprime_reduced,pressure_tensor_Cprime=-2*pressure_tensor,pressure_tensor_Qpprime_3over2=2*pressure_tensor,Cprime=Cprime,F0prime_direct=direct_F0,F0prime_joint_heat=B_F0prime,F0prime_joint_heat_residual=direct_F0-B_F0prime,gradient_B0_norm2=gradB0,joint_heat_terms=Bterms,nonlinear_split=B_nonlin_split,nonlinear_split_residual=B_nonlin_residual,gradient_K0_norm2=gradK0,gradient_A0_norm2=gradA0,gradient_K0_A0_cross=gradCross,gradient_square_identity_residual=gradB0-gradK0-gradA0-2*gradCross,gradient_half_dot=grad_half_dot,gradient_half_dot_terms=Testterms,gradient_half_dot_residual=grad_half_dot-sum(Testterms.values()),gradient_transport_identity_residual=grad_adv_direct-grad_adv_strain,mixed_visc_record_pair=mvisc,remaining_visc_after_quarter=remaining_visc,remaining_visc_terms=remaining_visc_terms,remaining_visc_residual=remaining_visc-sum(remaining_visc_terms.values()),pure_strain_verified_residual=nu*pure_strain_residual,pure_strain_lower_bound=nu*pure_strain_lower,strain_fourth_sources=S4terms,F0prime_reduced=reduced_F0,F0prime_coupled=direct_C_coupled,F0prime_residual=direct_F0-reduced_F0,F0prime_coupling_residual=direct_F0-direct_C_coupled,terms=terms)
 for r,scale in [('pressure_identity_residual',max(abs(Pp),4*F0)),('A2_identity_residual',q2),('pressure_variance_residual',max(abs(qdot),abs(pressure_tensor))),('F0prime_residual',sum(abs(v) for v in terms.values())),('F0prime_coupling_residual',sum(abs(v) for v in terms.values()))]:
  assert abs(data[r])<1e-8*max(1,scale),(r,data[r],scale)
 return data
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('path');p.add_argument('--cut',type=int,default=26);p.add_argument('--grid',type=int,default=160);a=p.parse_args();print(json.dumps(run(a.path,a.cut,a.grid),indent=2))

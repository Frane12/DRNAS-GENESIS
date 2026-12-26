"""Exact signed polynomial H′ at degree6 center states, all modes. H″ output derivative ALONG CENTER (not actual until correction)."""
from event_residual_pade import *
def om_int(v,k):
 return (-(k[1]*v[5]-k[2]*v[3]),k[1]*v[4]-k[2]*v[2],-(k[2]*v[1]-k[0]*v[5]),k[2]*v[0]-k[0]*v[4],-(k[0]*v[3]-k[1]*v[1]),k[0]*v[2]-k[1]*v[0])
def pair_products(ai,oi,n):
 # full Sω and symmetric ω⊗ω coefficients. S uses 1/2 outside integer accumulation.
 pairs=[(j,n-j) for j in range(len(ai)) if 0<=n-j<len(ai)]
 Ds=[ai[j][0]*ai[l][0] for j,l in pairs];den=math.lcm(*Ds);out={}
 for (j,h),d in zip(pairs,Ds):
  fac=den//d;A=ai[j][1];O=oi[j][1];B=list(oi[h][1].items())
  for k,u in A.items():
   ko=O[k];kx,ky,kz=k
   ux,ui,uy,uj,uz,ul=u;ox,oii,oy,oj,oz,ol=ko
   for l,w in B:
    wx,wi,wy,wj,wz,wl=w
    m=(kx+l[0],ky+l[1],kz+l[2]);z=out.get(m)
    if z is None:z=[0]*18;out[m]=z
    kr=kx*wx+ky*wy+kz*wz;ki=kx*wi+ky*wj+kz*wl
    ur=ux*wx-ui*wi+uy*wy-uj*wj+uz*wz-ul*wl
    uq=ux*wi+ui*wx+uy*wj+uj*wy+uz*wl+ul*wz
    # i[u(k)(k dot ω(l))+k(u(k) dot ω(l))] exactly 2Sω
    z[0]-=(ux*ki+ui*kr+kx*uq)*fac;z[1]+=(ux*kr-ui*ki+kx*ur)*fac
    z[2]-=(uy*ki+uj*kr+ky*uq)*fac;z[3]+=(uy*kr-uj*ki+ky*ur)*fac
    z[4]-=(uz*ki+ul*kr+kz*uq)*fac;z[5]+=(uz*kr-ul*ki+kz*ur)*fac
    # six symmetric tensor entries: xx, yy, zz, xy, xz, yz
    z[6]+=(ox*wx-oii*wi)*fac;z[7]+=(ox*wi+oii*wx)*fac
    z[8]+=(oy*wy-oj*wj)*fac;z[9]+=(oy*wj+oj*wy)*fac
    z[10]+=(oz*wz-ol*wl)*fac;z[11]+=(oz*wl+ol*wz)*fac
    z[12]+=(ox*wy-oii*wj)*fac;z[13]+=(ox*wj+oii*wy)*fac
    z[14]+=(ox*wz-oii*wl)*fac;z[15]+=(ox*wl+oii*wz)*fac
    z[16]+=(oy*wz-oj*wl)*fac;z[17]+=(oy*wl+oj*wz)*fac
 so={k:tuple(v[:6]) for k,v in out.items() if any(v[:6])};ww={k:tuple(v[6:]) for k,v in out.items() if any(v[6:])}
 return (2*den,so),(den,ww)
def dot_int(A,B,power=0,sign=1):
 da,U=A;db,V=B;z=0
 for k,u in U.items():
  v=V.get(k)
  if v is not None:z+=sum(x*y for x,y in zip(u,v))*(sum(i*i for i in k)**power if power else 1)
 return F(sign*z,da*db)
def pressure_terms(N,W):
 # q=div(u·∇u)=-div N, p=(-Δ)^-1 q, K=-k⊗k p.
 dn,U=N;dw,V=W;iso=0;full=F(0)
 for k,n in U.items():
  if not any(k) or k not in V:continue
  x,y,z=k;w=V[k];qre=x*n[1]+y*n[3]+z*n[5];qim=-(x*n[0]+y*n[2]+z*n[4]);kk=x*x+y*y+z*z
  trace_re=w[0]+w[2]+w[4];trace_im=w[1]+w[3]+w[5]
  iso+=qre*trace_re+qim*trace_im
  rr=x*x*w[0]+y*y*w[2]+z*z*w[4]+2*x*y*w[6]+2*x*z*w[8]+2*y*z*w[10]
  ii=x*x*w[1]+y*y*w[3]+z*z*w[5]+2*x*y*w[7]+2*x*z*w[9]+2*y*z*w[11]
  full+=F(qre*rr+qim*ii,kk)
 return F(iso,3*dn*dw),full/(dn*dw)
def mixed_visc(A,W):
 da,U=A;dw,V=W;z=0
 for k,u in U.items():
  w=V.get(k)
  if w is None:continue
  x,y,z0=k;kk=x*x+y*y+z0*z0
  # Delta S=-|k|² i(k_i u_j+k_j u_i)/2, offdiag doubled.
  pairs=[(0,0,x,x),(1,1,y,y),(2,2,z0,z0),(0,1,x,y),(0,2,x,z0),(1,2,y,z0)]
  for i0,(i,j,ki,kj) in enumerate(pairs):
   pr=ki*u[2*j]+kj*u[2*i];pi=ki*u[2*j+1]+kj*u[2*i+1]
   z+=-kk*(-pi*w[2*i0]+pr*w[2*i0+1])*(1 if i==j else 2)
 return F(z,2*da*dw)
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--degree',type=int,default=6);ap.add_argument('--max-order',type=int);ap.add_argument('--out');x=ap.parse_args();d=x.degree;M=x.max_order if x.max_order is not None else 4*d
 u,_,_,_=shape((0,-1,1,-1),1);nu=F(1,46750);a,_,Ns=jets(u,nu,d);c=a[:d+1];ai=[to_int(v) for v in c];oi=[(D,{k:om_int(v,k) for k,v in U.items()}) for D,U in ai]
 # compute all required quadratic coefficient fields through min(M,2d); no frequency pruning
 qmax=min(M,2*d);sos=[];wws=[];ns=[]
 pad=ai+[(1,{}) for i in range(d)]
 for n in range(qmax+1):
  so,ww=pair_products(ai,oi,n);sos.append(so);wws.append(ww)
  ns.append(to_int(Ns[n] if n<len(Ns) else nonlinear_int(pad,n)))
  print('PAIR',n,len(so[1]),len(ww[1]),len(ns[-1][1]),flush=True)
 result={name:[] for name in ('stretch','iso_pressure','aniso_pressure','visc_omega','visc_mixed','Dprime_nonlinear','Dprime_diffusion','Pprime','Dprime','Hprime')}
 for n in range(M+1):
  stretch=sum(dot_int(sos[j],sos[n-j]) for j in range(len(sos)) if 0<=n-j<len(sos))
  pp=[pressure_terms(ns[j],wws[n-j]) for j in range(len(ns)) if 0<=n-j<len(wws)]
  iso=sum(x[0] for x in pp);pressure=sum(x[1] for x in pp);aniso=pressure-iso
  visc=-2*nu*sum(dot_int(oi[j],sos[n-j],1) for j in range(len(oi)) if 0<=n-j<len(sos))
  mix=nu*sum(mixed_visc(ai[j],wws[n-j]) for j in range(len(ai)) if 0<=n-j<len(wws))
  assert mix==0,(n,mix)
  dn=2*nu*sum(dot_int(ai[j],ns[n-j],2) for j in range(len(ai)) if 0<=n-j<len(ns))
  dv=-2*nu*nu*sum(dot_int(ai[j],ai[n-j],3) for j in range(len(ai)) if 0<=n-j<len(ai))
  Pp=stretch+iso+aniso+visc+mix;Dp=dn+dv;Hp=Pp-Dp
  if n<d-1:assert Hp==F((n+2)*(n+1),2)*energy_coeff(a,n+2,1),(n,Hp)
  for key,val in zip(result,(stretch,iso,aniso,visc,mix,dn,dv,Pp,Dp,Hp)):result[key].append(F(val))
  print('HPRIME_ROW',json.dumps(portable(dict(n=n,**{k:v[-1] for k,v in result.items()}))),flush=True)
 assert result['iso_pressure'][0]==F(-5147,384)
 assert result['aniso_pressure'][0]==F(221917,15360)
 assert result['Hprime'][0]==F(8109040286227,1678512000000)
 out=dict(degree=d,max_order=M,states='exact full NS vector field diagnostic Hprime evaluated on polynomial center v(t)',parts=result,
          center_derivatives={k:derivative(v) for k,v in result.items()},scope='Derivative of diagnostics along v; actual F(v) Hsecond requires subtract Frechet residual, true u needs separate analytic error enclosure.')
 print('HPRIME_COMPLETE',json.dumps(portable(out)),flush=True)
 if x.out:pathlib.Path(x.out).write_text(json.dumps(portable(out),indent=2))
if __name__=='__main__':main()

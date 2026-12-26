from coupled_pressure_curvature_core import *
def scalar_add(A,B):return {k:add(A.get(k,Z),B.get(k,Z)) for k in set(A)|set(B)}
def scalar_scale(A,c):return {k:scl(v,c) for k,v in A.items()}
def vecdotconv(A,B):
 out={}
 for k,U in A.items():
  for l,V in B.items():
   m=tuple(a+b for a,b in zip(k,l));out[m]=add(out.get(m,Z),sums(mul(a,b) for a,b in zip(U,V)))
 return out
def matcontract(A,B,transpose=False):
 out={}
 for k,U in A.items():
  for l,V in B.items():
   m=tuple(a+b for a,b in zip(k,l));z=sums(mul(U[i][j],V[j][i] if transpose else V[i][j]) for i in range(3) for j in range(3));out[m]=add(out.get(m,Z),z)
 return out
def matmatconv(A,B):
 out={}
 for k,U in A.items():
  for l,V in B.items():
   m=tuple(a+b for a,b in zip(k,l));M=tuple(tuple(sums(mul(U[i][p],V[p][j]) for p in range(3)) for j in range(3)) for i in range(3));old=out.get(m,((Z,Z,Z),(Z,Z,Z),(Z,Z,Z)));out[m]=tuple(tuple(add(M[i][j],old[i][j]) for j in range(3)) for i in range(3))
 return out
def scalarinner(A,B):return sum(v[0]*B.get(k,Z)[0]+v[1]*B.get(k,Z)[1] for k,v in A.items())
def tracefree_poisson(q):
 return {k:tuple(tuple(scl(v,(F(1,3) if i==j else F(0))-F(k[i]*k[j],sum(t*t for t in k))) for j in range(3)) for i in range(3)) for k,v in q.items() if any(k)}
def advect_vec(u,v):
 out={}
 for k,U in u.items():
  for l,V in v.items():
   m=tuple(a+b for a,b in zip(k,l));fac=mul(I,dotk(l,U));z=tuple(scl(mul(fac,x),-1) for x in V);out[m]=tuple(add(a,b) for a,b in zip(out.get(m,(Z,Z,Z)),z))
 return out
def detailed():
 nu=F(1,46750);u,N,P,A2=shape((0,-1,1,-1),1);p=pressure(u);w=flow_tangent(u,N,p,nu);pt=pressure_t(u,w)
 G={k:tuple(tuple(mul(I,scl(v[i],k[j])) for j in range(3)) for i in range(3)) for k,v in u.items()};S=strain_fourier(u);K=hess_fourier(p);Ki,K0=split_pressure_tensor(K);om=curl_fourier(u);omt=curl_fourier(w);So=matvec_conv(S,om);q=matcontract(G,G,True);assert all(q.get(k,Z)==scl(p.get(k,Z),sum(x*x for x in k)) for k in set(q)|set(p))
 om2=vecdotconv(om,om);qgrad={k:tuple(mul(I,scl(v,k[i])) for i in range(3)) for k,v in q.items()}
 sources={'strain_cubic':scalar_scale(matcontract(matmatconv(S,S),S,True),-2),'vorticity_stretch':scalar_scale(vecdotconv(om,So),F(-3,2)),'strain_pressure_aniso':scalar_scale(matcontract(S,K0),-2),'viscosity_trace':scalar_scale(matcontract(G,lap_mat(G),True),2*nu),'transport':scalar_scale(vecdotconv(u,qgrad),-1)}
 qt={}
 for Q in sources.values():qt=scalar_add(qt,Q)
 assert all(qt.get(k,Z)==scl(pt.get(k,Z),sum(x*x for x in k)) for k in set(qt)|set(pt))
 ans={}
 for name,Q in sources.items():
  iso=scalarinner(Q,om2)/3;ani=-inner(om,matvec_conv(tracefree_poisson(Q),om))
  ans[name]=dict(iso=iso,aniso=ani,total=iso+ani,mean=Q.get((0,0,0),Z))
 assert sum(v['iso'] for v in ans.values())==F(14086391,4896000) and sum(v['aniso'] for v in ans.values())==F(-1289852393,215424000)
 o_sources={'stretch':So,'transport':advect_vec(u,om),'viscosity':{k:tuple(scl(z,nu) for z in v) for k,v in lap_vec(om).items()}}
 assert all(tuple(sums(A.get(k,(Z,Z,Z))[i] for A in o_sources.values()) for i in range(3))==omt.get(k,(Z,Z,Z)) for k in set(omt)|set().union(*(set(A) for A in o_sources.values())))
 O={}
 for name,v in o_sources.items():
  iso=-2*inner(v,matvec_conv(Ki,om));ani=-2*inner(v,matvec_conv(K0,om));O[name]=dict(iso=iso,aniso=ani,total=iso+ani)
 assert sum(v['iso'] for v in O.values())==F(110246953,35904000) and sum(v['aniso'] for v in O.values())==F(-358775603,71808000)
 print('DETAILED',json.dumps(portable(dict(qt=ans,omega_t=O))))
 print('APPROX',dict(qt={k:{i:float(v) for i,v in t.items() if i!='mean'} for k,t in ans.items()},omega_t={k:{i:float(v) for i,v in t.items()} for k,t in O.items()}))
if __name__=='__main__':detailed()

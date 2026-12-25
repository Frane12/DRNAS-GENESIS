"""Full Fourier Poisson anisotropic pressure/gradient source exact actual jet panel."""
from amplitude_compression_H_core import *
def mc(A,B):return [[a+b for a,b in zip(u,v)] for u,v in zip(A,B)]
def ms(A,B):return [[a-b for a,b in zip(u,v)] for u,v in zip(A,B)]
def mx(A,c):return [[a*c for a in row] for row in A]
def tr(A):return sum(A[i][i] for i in range(3))
def frob(A,B):return sum(a*b for u,v in zip(A,B) for a,b in zip(u,v))
def sym(A):return [[(A[i][j]+A[j][i])/2 for j in range(3)] for i in range(3)]
def dev(A):
 t=tr(A)/3
 return [[A[i][j]-(t if i==j else 0) for j in range(3)] for i in range(3)]
def zeros():return [[F(0)]*3 for i in range(3)]
def sum_mat(seq):
 A=zeros()
 for B in seq:A=mc(A,B)
 return A
CACHE={}
def v_at(u,x,di=()):
 key=(id(u),x,tuple(sorted(di)))
 if key in CACHE:return CACHE[key]
 vals=[sums(mul(mul(v[i],genphase(k,x)),factor(k,di)) for k,v in u.items()) for i in range(3)]
 assert all(v[1]==0 for v in vals);r=tuple(v[0] for v in vals);CACHE[key]=r
 return r
def p_at(p,x,di):
 key=(id(p),x,tuple(sorted(di)))
 if key in CACHE:return CACHE[key]
 v=sums(mul(mul(a,genphase(k,x)),factor(k,di)) for k,a in p.items());assert v[1]==0;CACHE[key]=v[0];return v[0]
def G_at(u,x,di=()):return [[v_at(u,x,di+(j,))[i] for j in range(3)] for i in range(3)]
def K_at(p,x,di=()):return [[p_at(p,x,di+(i,j)) for j in range(3)] for i in range(3)]
def lapG(u,x,di=()):return sum_mat(G_at(u,x,di+(m,m)) for m in range(3))
def material_endpoint(u,p,x,nu):
 G=G_at(u,x);K=K_at(p,x);lap=lapG(u,x)
 assert tr(G)==0 and tr(K)==-tr(matrixprod(G,G))
 DG=mc(ms(mx(matrixprod(G,G),F(-1)),K),mx(lap,nu))
 return dict(G=G,K=K,lap=lap,DG=DG,ggrad=tuple(G_at(u,x,(m,)) for m in range(3)),u=v_at(u,x))
def flow_tangent(u,N,p,nu):
 w={}
 for k in set(u)|set(N)|set(p):
  w[k]=tuple(add(add(N.get(k,(Z,Z,Z))[i],mul(scl(I,-k[i]),p.get(k,Z))),scl(u.get(k,(Z,Z,Z))[i],-nu*sum(a*a for a in k))) for i in range(3))
 assert all(dotk(k,v)==Z for k,v in w.items())
 return w
def tangent_conv(u,w):
 Nt={}
 for k,U in u.items():
  for l,V in w.items():
   m=tuple(a+b for a,b in zip(k,l));a=dotk(k,V);b=dotk(l,U)
   g=mul(I,scl(b,-1));h=mul(I,scl(a,-1))
   v=tuple(add(mul(g,v),mul(h,x)) for v,x in zip(V,U))
   Nt[m]=tuple(add(x,y) for x,y in zip(Nt.get(m,(Z,Z,Z)),v))
 return Nt
def row(abc,h,P,A2,nu,x,y,U,V):
 T=ms(U['G'],V['G']);TS=sym(T);dK=ms(U['K'],V['K']);TA=ms(U['DG'],V['DG']);dQQ=ms(matrixprod(U['G'],U['G']),matrixprod(V['G'],V['G']));dlap=ms(U['lap'],V['lap'])
 N=-frob(T,dQQ);PC=-frob(T,dK);assert PC==-frob(TS,dev(dK))
 vf=nu*frob(T,dlap)
 mid=mx(mc(U['G'],V['G']),F(1,2))
 assert N==-frob(T,mc(matrixprod(mid,T),matrixprod(T,mid)))
 trueLoss=nu*sum(frob(ms(du,dv),ms(du,dv)) for du,dv in zip(U['ggrad'],V['ggrad']))
 Gamma=frob(T,T)/2;Gp=frob(T,TA);assert Gp==N+PC+vf
 return dict(abc=abc,h=h,nu=nu,x=x,y=y,P=P,D=nu*A2,H=P-nu*A2,Gamma=Gamma,Gamma_prime=Gp,self_prod=N,pressure=PC,contract=-PC,visc_direct=vf,true_loss=trueLoss,diffusion=nu*frob(T,dlap)+trueLoss,U=U,V=V,T=T,DT=TA,dK=dK,dQQ=dQQ)
def second(u,N,p,nu,x,y,r,w=None,pt=None,Hprime=None):
 if w is None:w=flow_tangent(u,N,p,nu)
 if pt is None:pt=pressure_t(u,w)
 def endpoint(X,E):
  G,K,DG=E['G'],E['K'],E['DG'];U=E['u']
  DK=mc(K_at(pt,X),sum_mat(mx(K_at(p,X,(m,)),U[m]) for m in range(3)))
  Dlap=mc(lapG(w,X),sum_mat(mx(lapG(u,X,(m,)),U[m]) for m in range(3)))
  DQQ=mc(matrixprod(DG,G),matrixprod(G,DG))
  DDG=mc(ms(mx(DQQ,F(-1)),DK),mx(Dlap,nu))
  # Independent actual convective derivative of G
  assert DG==mc(G_at(w,X),sum_mat(mx(G_at(u,X,(m,)),U[m]) for m in range(3)))
  return DK,Dlap,DQQ,DDG
 Ku,Lu,Qu,Du=endpoint(x,r['U']);Kv,Lv,Qv,Dv=endpoint(y,r['V'])
 T,DT=r['T'],r['DT'];dDK=ms(Ku,Kv);dDlap=ms(Lu,Lv);dDQQ=ms(Qu,Qv);dDD=ms(Du,Dv)
 pp=-frob(DT,r['dK'])-frob(T,dDK)
 np=-frob(DT,r['dQQ'])-frob(T,dDQQ)
 vp=nu*(frob(DT,ms(r['U']['lap'],r['V']['lap']))+frob(T,dDlap))
 Gpp=frob(DT,DT)+frob(T,dDD);assert Gpp==pp+np+vp
 if Hprime is None:
  Nt=tangent_conv(u,w)
  Hprime=sum(sum(k0*k0 for k0 in k)*(normdot(W,N.get(k,(Z,Z,Z)))+normdot(u.get(k,(Z,Z,Z)),Nt.get(k,(Z,Z,Z)))) for k,W in w.items())-2*nu*sum(sum(k0*k0 for k0 in k)**2*normdot(U,w.get(k,(Z,Z,Z))) for k,U in u.items())
 r.update(pressure_prime=pp,self_prime=np,visc_prime=vp,Gamma_second=Gpp,Hprime=Hprime,DKU=Ku,DKV=Kv)
 return r
def target(r): return r['H']>0 and r['pressure']>=0 and r['self_prod']>0 and r['Gamma_prime']>0
def strict(r):return target(r) and r['pressure']>0
def getrow(abc,h,nu,x,y,needsecond=True):
 CACHE.clear();u,N,P,A2=shape(abc,h);p=pressure(u)
 r=row(abc,h,P,A2,nu,x,y,material_endpoint(u,p,x,nu),material_endpoint(u,p,y,nu))
 if needsecond and strict(r):r=second(u,N,p,nu,x,y,r)
 return r
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--out');x=ap.parse_args();rows=[];ranges=[]
 for abc,h,nmax in choose_data():
  u,N,P,A2=shape(abc,h);p=pressure(u)
  CACHE.clear()
  # Full exact positive-H field; all 15 prior pair geometries, no endpoint speed or compression restriction.
  for nu in [nmax*F(1,1000),nmax/2,nmax*F(99,100)]:
   CACHE.clear();w=flow_tangent(u,N,p,nu);pt=None;hp=None
   endpoints={a:material_endpoint(u,p,a,nu) for a in set(z for xy in angles() for z in xy)}
   for X,Y in angles():
    r=row(abc,h,P,A2,nu,X,Y,endpoints[X],endpoints[Y])
    if strict(r):
     if pt is None:pt=pressure_t(u,w)
     r=second(u,N,p,nu,X,Y,r,w,pt,hp);hp=r['Hprime']
    rows.append(r)
  CACHE.clear()
  # separate fixed-field continuous ν interval first-order proof (pressure/self independent ν and Γ′ affine)
  for X,Y in angles():
   r0=row(abc,h,P,A2,F(0),X,Y,material_endpoint(u,p,X,F(0)),material_endpoint(u,p,Y,F(0)))
   r1=row(abc,h,P,A2,nmax,X,Y,material_endpoint(u,p,X,nmax),material_endpoint(u,p,Y,nmax))
   if r0['pressure']>0 and r0['self_prod']>0 and min(r0['Gamma_prime'],r1['Gamma_prime'])>0:ranges.append(dict(abc=abc,h=h,x=X,y=Y,nu_critical=nmax,low=r0,high=r1))
 queries={
 'positive_H_nonnegative_pressure_self_gradient_growth':target,
 'positive_H_strict_pressure_self_gradient_growth':strict,
 'positive_H_pressure_gradient_growth_true_loss_positive':lambda r:strict(r) and r['true_loss']>0,
 'positive_H_pressure_gradient_growth_direct_visc_negative':lambda r:strict(r) and r['visc_direct']<0,
 'positive_H_pressure_self_and_gradient_accelerating':lambda r:strict(r) and r['pressure_prime']>0 and r['self_prime']>0 and r['Gamma_second']>0,
 'positive_H_pressure_weakening_gradient_convex':lambda r:strict(r) and r['pressure_prime']<0 and r['Gamma_second']>0,
 'positive_H_pressure_and_Hprime_positive_gradient_convex':lambda r:strict(r) and r['pressure_prime']>0 and r['Hprime']>0 and r['Gamma_second']>0,
 'positive_H_pressure_gradient_concave':lambda r:strict(r) and r['Gamma_second']<0,
 }
 print('RANGE_COUNT',len(ranges),'ROWS',len(rows),flush=True)
 for name,q in queries.items():
  g=[r for r in rows if q(r)]
  print('PANEL',json.dumps({'query':name,'qualifying':len(g),'total':len(rows),'first':portable(g[0]) if g else None}),flush=True)
 npos=[r for r in rows if r['self_prod']>0 and r['Gamma_prime']>0]
 print('PRESSURE_CLASS',len(npos),sum(r['pressure']>0 for r in npos),sum(r['pressure']==0 for r in npos),sum(r['pressure']<0 for r in npos),flush=True)
 g=[r for r in rows if strict(r)]
 if g:
  for name,k in [('pressure',lambda r:r['pressure']),('pressure_prime',lambda r:r['pressure_prime']),('Gamma_second',lambda r:r['Gamma_second'])]:
   print('BEST',json.dumps({'key':name,'row':portable(max(g,key=k))}),flush=True)
 if not x.out:return
 o=pathlib.Path(x.out);o.mkdir(parents=True,exist_ok=True)
 (o/'rational_catalog.json').write_text(json.dumps(portable(rows),indent=2));(o/'continuous_viscosity_ranges.json').write_text(json.dumps(portable(ranges),indent=2))
 n=len(rows);bits=(n-1).bit_length();N=n+bits;dom=[tuple(range(1,n+1))]
 for i in range(1,n+1):dom.extend((-i,(n+j+1)*(1 if ((i-1)>>j)&1 else -1)) for j in range(bits))
 for name,q in queries.items():
  good=[i+1 for i,r in enumerate(rows) if q(r)];gset=set(good)
  clauses=dom+[(-i,) for i in range(1,n+1) if i not in gset]
  assert set(-c[0] for c in clauses if len(c)==1)==set(range(1,n+1))-gset
  for i in range(1,n+1):
   vals={i}|{(n+j+1)*(1 if ((i-1)>>j)&1 else -1) for j in range(bits)}
   assert all(any(v in vals for v in c) for c in dom[1+(i-1)*bits:1+i*bits])
  cnf=o/(name+'.cnf');cert=o/(name+'.cert')
  cnf.write_text(f'p cnf {N} {len(clauses)}\n'+''.join(' '.join(map(str,c))+' 0\n' for c in clauses))
  result=subprocess.run([sys.executable,'runtime/core/run.py',str(cnf),str(cert),'--seconds','15','--audit-seconds','20','--mode','default'],text=True,capture_output=True,timeout=60)
  ans=json.loads(result.stdout);assert result.returncode==0 and ans['status']==('SAT' if good else 'UNSAT'),(name,result.stdout,result.stderr)
  info=dict(query=name,qualifying=len(good),status=ans['status'],native=ans,cnf_sha256=hashlib.sha256(cnf.read_bytes()).hexdigest(),certificate_sha256=hashlib.sha256(cert.read_bytes()).hexdigest())
  if good:
   ss=cert.read_text().split();assert ss[0]=='v';vals={int(s) for s in ss[1:] if int(s)}
   assert all((i in vals)!=(-i in vals) for i in range(1,N+1));assert all(any(v in vals for v in c) for c in clauses)
   chosen=[i for i in vals if 0<i<=n];assert len(chosen)==1 and chosen[0] in good
   r=rows[chosen[0]-1];w=getrow(tuple(r['abc']),r['h'],r['nu'],tuple(r['x']),tuple(r['y']));assert q(w)
   info['witness']=portable(w);(o/(name+'.witness.json')).write_text(json.dumps(portable(w),indent=2))
  print('CORE_RESULT',json.dumps(info),flush=True)
if __name__=='__main__':main()

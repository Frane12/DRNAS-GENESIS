"""Fitted scalar singularity law compatibility: exact actual Fourier H jets, algebraic viscosity roots."""
from exact_initial_event_jets import *
import contextlib,io
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def curl_fourier(u):
 o={}
 for k,U in u.items():
  v=[]
  for i,j in [(1,2),(2,0),(0,1)]:v.append(mul(I,add(scl(U[j],k[i]),scl(U[i],-k[j]))))
  o[k]=tuple(v)
 return o
def strain_fourier(u):
 return {k:tuple(tuple(mul(I,scl(add(scl(v[i],k[j]),scl(v[j],k[i])),F(1,2))) for j in range(3)) for i in range(3)) for k,v in u.items()}
def hess_fourier(p):
 return {k:tuple(tuple(scl(v,-k[i]*k[j]) for j in range(3)) for i in range(3)) for k,v in p.items()}
def matvec_conv(A,v):
 o={}
 for k,M in A.items():
  for l,U in v.items():
   m=tuple(a+b for a,b in zip(k,l));z=tuple(sums(mul(M[i][j],U[j]) for j in range(3)) for i in range(3));o[m]=tuple(add(a,b) for a,b in zip(o.get(m,(Z,Z,Z)),z))
 return {k:z for k,z in o.items() if any(x!=Z for x in z)}
def inner(A,B):return sum(normdot(v,getv(B,k)) for k,v in A.items())
def lap_vec(u):return {k:tuple(scl(v,-sum(x*x for x in k)) for v in U) for k,U in u.items()}
def lap_mat(A):return {k:tuple(tuple(scl(z,-sum(x*x for x in k)) for z in row) for row in M) for k,M in A.items()}
def base_parts(abc,h):
 u,N,P,A2=shape(abc,h);p=pressure(u);om=curl_fourier(u);S=strain_fourier(u);K=hess_fourier(p)
 So=matvec_conv(S,om);Ko=matvec_conv(K,om)
 pd=inner(So,So);pp=-inner(om,Ko);pv1=2*inner(lap_vec(om),So);pv2=inner(om,matvec_conv(lap_mat(S),om))
 assert pv2==0 # exact integrated viscous deformation flux
 dn=2*sum(sum(k0*k0 for k0 in k)**2*normdot(U,getv(N,k)) for k,U in u.items())
 dv=-2*sum(sum(k0*k0 for k0 in k)**3*normdot(U,U) for k,U in u.items())
 Z0=inner(om,om);assert Z0>0 and P==inner(om,So)
 return dict(abc=abc,h=h,Z0=Z0,P=P,A2=A2,nu_critical=P/A2,pdef=pd,ppress=pp,pvisc1=pv1,pvisc2=pv2,dnonlin=dn,dvisc=dv),u
def poly_add(a,b):return [sum(z) for z in it.zip_longest(a,b,fillvalue=F(0))]
def poly_mul(a,b):
 z=[F(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):z[i+j]+=x*y
 return trim(z)
def poly_scale(a,b):return trim([x*b for x in a])
def gcd_poly(a,b):
 a=trim(a);b=trim(b)
 while any(b):a,b=b,rem(a,b)
 if not any(a):return [F(0)]
 return [x/a[-1] for x in a]
def root_square(x,den=10**36):
 a=math.isqrt(x.numerator);b=math.isqrt(x.denominator)
 if a*a==x.numerator and b*b==x.denominator:return F(a,b),F(a,b)
 n=math.isqrt(x.numerator*den*den//x.denominator);return F(n,den),F(n+1,den)
def quadratic_roots(a):
 a=trim(a)
 if len(a)==1:return []
 if len(a)==2:
  x=-a[0]/a[1];return [(x,x)] if 0<x<1 else []
 c,b,A=a;dis=b*b-4*A*c
 if dis<0:return []
 lo,hi=root_square(dis)
 out=[]
 for sign in (-1,1):
  x,y=(-b+sign*lo)/(2*A),(-b+sign*hi)/(2*A);x,y=min(x,y),max(x,y)
  if y<=0 or x>=1:continue
  if x==y and 0<x<1:out.append((x,y))
  elif 0<x<y<1:out.append((x,y))
  else:raise ArithmeticError('root interval boundary needs refinement')
 return sorted(set(out))
def interval_poly(a,lo,hi):
 zlo=zhi=F(0)
 for n,x in enumerate(a):
  p,q=x*lo**n,x*hi**n;zlo+=min(p,q);zhi+=max(p,q)
 return zlo,zhi
def hsecond(u,nu):
 # exact all generated modes through a3, validated in prior code
 with contextlib.redirect_stdout(io.StringIO()):a,ps,ns=jets(u,nu,3)
 Zs=[energy_coeff(a,n,1) for n in range(4)]
 return Zs[2],3*Zs[3]
def field_audit(abc,h):
 r,u=base_parts(abc,h);P=r['P'];Z0=r['Z0'];n=r['nu_critical']
 H=[P,-P];Hp=[r['pdef']+r['ppress'],n*(r['pvisc1']+r['pvisc2']-r['dnonlin']),-n*n*r['dvisc']]
 K=poly_add(poly_scale(Hp,Z0),poly_scale(poly_mul(H,H),-6))
 roots=quadratic_roots(K)
 # exact polynomial in x=ν/ν*, from degree ≤3 and four distinct rational x samples
 vals=[]
 for x in (F(0),F(1,3),F(2,3),F(1)):
  hp,hpp=hsecond(u,n*x);assert hp==polyval(Hp,x)
  vals.append(hpp)
 d1=vals[1]-vals[0];d2=vals[2]-2*vals[1]+vals[0];d3=vals[3]-3*vals[2]+3*vals[1]-vals[0]
 Hpp=[vals[0],3*(d1-d2/2+d3/3),9*(d2-d3)/2,27*d3/6]
 K2=poly_add(poly_scale(Hpp,Z0*Z0),poly_scale(poly_mul(poly_mul(H,H),H),-60))
 g=gcd_poly(K,K2)
 r.update(H_poly=H,Hp_poly=Hp,Hpp_poly=Hpp,K_poly=K,K2_poly=K2,gcd=g,roots=[])
 for lo,hi in roots:
  zlo,zhi=interval_poly(K2,lo,hi);Hm=P*(1-hi);HM=P*(1-lo);assert Hm>0
  # evaluate shared algebraic root by gcd; if interval contains zero and gcd=1 refine needed, not assume equality.
  if zlo>0:sg=1
  elif zhi<0:sg=-1
  elif lo==hi:sg=0;assert polyval(K2,lo)==0
  else:
   if len(g)==1:sg=None
   else:
    # gcd degree<=2: identify whether this K root shared
    sg=0 if any(not (b<lo or a>hi) for a,b in quadratic_roots(g)) else None
  vals=[z/(60*h0**3) for z in (zlo,zhi) for h0 in (Hm,HM)]
  r['roots'].append(dict(x_lo=lo,x_hi=hi,nu_lo=n*lo,nu_hi=n*hi,K2_lo=zlo,K2_hi=zhi,K2_sign=sg,ratio2_lo=min(vals),ratio2_hi=max(vals)))
 return r
def sample(r,x):
 H=polyval(r['H_poly'],x);Hp=polyval(r['Hp_poly'],x);Hpp=polyval(r['Hpp_poly'],x);K=polyval(r['K_poly'],x);K2=polyval(r['K2_poly'],x);nu=r['nu_critical']*x
 assert H>0
 pp=r['pdef']+r['ppress']+nu*(r['pvisc1']+r['pvisc2']);dp=nu*r['dnonlin']+nu*nu*r['dvisc'];assert Hp==pp-dp
 return dict(abc=r['abc'],h=r['h'],x=x,nu=nu,Z0=r['Z0'],H=H,Hp=Hp,Hpp=Hpp,K=K,K2=K2,fit_a=H/r['Z0']**3,
             ratio1=K/(6*H*H),ratio2=K2/(60*H**3),Pprime=pp,Dprime=dp,pdef=r['pdef'],ppress=r['ppress'],pvisc=nu*(r['pvisc1']+r['pvisc2']),dnonlin=nu*r['dnonlin'],dvisc=nu*nu*r['dvisc'])
def fields_iter():
 # entirely actual previous productive full 3D fields; broaden to all productive geometries within previous coefficient panel.
 for abc,h,u,P,A2 in genfield():yield abc,h
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--out');x=ap.parse_args();rows=[];fields=[]
 for abc,h in fields_iter():
  r=field_audit(abc,h);fields.append(r)
  for a in map(F,('1/1000','1/100','1/10','1/2','9/10','99/100')):rows.append(sample(r,a))
 print('FIELD_COUNT',len(fields),'ROW_COUNT',len(rows),'K_ROOT_FIELDS',sum(bool(r['roots']) for r in fields),'K_ROOTS',sum(len(r['roots']) for r in fields),'K2_MATCH_ROOTS',sum(v['K2_sign']==0 for r in fields for v in r['roots']),'K2_UNRESOLVED',sum(v['K2_sign'] is None for r in fields for v in r['roots']),flush=True)
 for r in fields:
  if r['roots']:print('ROOT',json.dumps(portable(r)),flush=True)
 queries={
  'K_exact_match':lambda r:r['K']==0,
  'K_positive':lambda r:r['K']>0,
  'K_negative':lambda r:r['K']<0,
  'K_within_1_percent':lambda r:abs(r['ratio1'])<=F(1,100),
  'K_within_10_percent':lambda r:abs(r['ratio1'])<=F(1,10),
  'K_and_K2_within_10_percent':lambda r:abs(r['ratio1'])<=F(1,10) and abs(r['ratio2'])<=F(1,10),
  'K_and_K2_exact_match':lambda r:r['K']==0 and r['K2']==0,
  'K_positive_pressure_dominant':lambda r:r['K']>0 and r['ppress']>r['pdef'],
 }
 for name,q in queries.items():
  g=[r for r in rows if q(r)]
  print('PANEL',json.dumps({'query':name,'qualifying':len(g),'total':len(rows),'first':portable(g[0]) if g else None}),flush=True)
 for name,k in [('nearest_first',lambda r:abs(r['ratio1'])),('nearest_joint',lambda r:max(abs(r['ratio1']),abs(r['ratio2'])))]:
  print('BEST',json.dumps({'key':name,'row':portable(min(rows,key=k))}),flush=True)
 if not x.out:return
 o=pathlib.Path(x.out);o.mkdir(parents=True,exist_ok=True)
 (o/'rational_catalog.json').write_text(json.dumps(portable(rows),indent=2));(o/'continuous_viscosity_algebra.json').write_text(json.dumps(portable(fields),indent=2))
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
   r=rows[chosen[0]-1];w=sample(field_audit(tuple(r['abc']),r['h']),r['x']);assert q(w)
   info['witness']=portable(w);(o/(name+'.witness.json')).write_text(json.dumps(portable(w),indent=2))
  print('CORE_RESULT',json.dumps(info),flush=True)
if __name__=='__main__':main()

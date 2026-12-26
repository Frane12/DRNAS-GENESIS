"""Actual isotropic/aniso GLOBAL enstrophy pressure source and curvature exact panel."""
from fitted_singularity_compatibility_core import *
import random
def split_pressure_tensor(K):
 iso={};dev={}
 for k,M in K.items():
  trc=scl(sums(M[i][i] for i in range(3)),F(1,3))
  iso[k]=tuple(tuple(trc if i==j else Z for j in range(3)) for i in range(3))
  dev[k]=tuple(tuple(add(M[i][j],scl(iso[k][i][j],-1)) for j in range(3)) for i in range(3))
 return iso,dev
def shape_generic(u):
 N=conv(u);P=sum(sum(t*t for t in k)*normdot(U,getv(N,k)) for k,U in u.items())
 if P<0:u={k:tuple(scl(z,-1) for z in v) for k,v in u.items()};P=-P;N=conv(u)
 if P==0:return None
 A2=sum(sum(t*t for t in k)**2*normdot(U,U) for k,U in u.items())
 return u,N,P,A2
def audit_shape(u,N,P,A2,meta):
 p=pressure(u);om=curl_fourier(u);S=strain_fourier(u);K=hess_fourier(p);Ki,Ka=split_pressure_tensor(K)
 So=matvec_conv(S,om);Kio=matvec_conv(Ki,om);Kao=matvec_conv(Ka,om)
 pd=inner(So,So);pi=-inner(om,Kio);pa=-inner(om,Kao)
 pv1=2*inner(lap_vec(om),So);pv2=inner(om,matvec_conv(lap_mat(S),om));assert pv2==0 and P==inner(om,So)
 dn=2*sum(sum(k0*k0 for k0 in k)**2*normdot(U,getv(N,k)) for k,U in u.items());dv=-2*sum(sum(k0*k0 for k0 in k)**3*normdot(U,U) for k,U in u.items())
 Z0=inner(om,om);nmax=P/A2;Hprime=[pd+pi+pa,pv1+pv2-dn,-dv]
 # derivative of all signed P' and D' terms along arbitrary actual tangent w.
 # Actual w=w0+ν∆u, derivative functional linear in w, exact pressure_t linear in w.
 def derivative_parts(w):
  pt=pressure_t(u,w);Nt=tangent_conv(u,w);omt=curl_fourier(w);St=strain_fourier(w);Kt=hess_fourier(pt);Kit,Kat=split_pressure_tensor(Kt)
  Sto=matvec_conv(St,om);Somt=matvec_conv(S,omt)
  ds=2*inner(So,Sto);dw=2*inner(So,Somt)
  iomega=-2*inner(omt,Kio);ihess=-inner(om,matvec_conv(Kit,om));aomega=-2*inner(omt,Kao);ahess=-inner(om,matvec_conv(Kat,om))
  v1=2*inner(lap_vec(omt),So);v2=2*inner(lap_vec(om),Sto);v3=2*inner(lap_vec(om),Somt)
  m1=2*inner(omt,matvec_conv(lap_mat(S),om));m2=inner(om,matvec_conv(lap_mat(St),om));assert m1+m2==0
  dn1=2*sum(sum(k0*k0 for k0 in k)**2*normdot(W,getv(N,k)) for k,W in w.items());dn2=2*sum(sum(k0*k0 for k0 in k)**2*normdot(U,getv(Nt,k)) for k,U in u.items());dv0=-4*sum(sum(k0*k0 for k0 in k)**3*normdot(U,getv(w,k)) for k,U in u.items())
  return dict(def_St=ds,def_omega=dw,iso_omega=iomega,iso_Hessian=ihess,aniso_omega=aomega,aniso_Hessian=ahess,visc_Deltaomega=v1,visc_St=v2,visc_omega=v3,mixed_omega=m1,mixed_St=m2,Dnonlin_w=dn1,Dnonlin_Nt=dn2,Dvisc=dv0)
 d0=derivative_parts(flow_tangent(u,N,p,F(0)));d1=derivative_parts(lap_vec(u));poly={name:[d0[name],d1[name]] for name in d0}
 # each derivative term's actual prefactor ν^j
 for name in poly:
  if name.startswith(('visc_','mixed_','Dnonlin_')):poly[name]=[F(0)]+poly[name]
  elif name=='Dvisc':poly[name]=[F(0),F(0)]+poly[name]
 sums=lambda keys:poly_add_many([poly[k] for k in keys])
 poly['deformation_total']=sums(['def_St','def_omega']);poly['iso_total']=sums(['iso_omega','iso_Hessian']);poly['aniso_total']=sums(['aniso_omega','aniso_Hessian']);poly['pressure_total']=sums(['iso_total','aniso_total']);poly['visc_total']=sums(['visc_Deltaomega','visc_St','visc_omega','mixed_omega','mixed_St']);poly['Dnonlin_total']=sums(['Dnonlin_w','Dnonlin_Nt']);poly['D_total']=sums(['Dnonlin_total','Dvisc'])
 poly['Hsecond']=poly_add(sums(['deformation_total','pressure_total','visc_total']),poly_scale(poly['D_total'],-1))
 # independent H′ and H″ exact actual time Taylor at ν*=1/2 for each shape
 hp,hpp=hsecond(u,nmax/2);assert hp==polyval(Hprime,nmax/2) and hpp==polyval(poly['Hsecond'],nmax/2)
 r=dict(meta=meta,Z0=Z0,P=P,A2=A2,nu_critical=nmax,source_def=pd,source_iso=pi,source_aniso=pa,source_visc_per_nu=pv1,source_mixed_per_nu=pv2,Dnonlin_per_nu=dn,Dvisc_per_nu2=dv,Hprime_poly=Hprime,curvature_polys=poly)
 return r
def poly_add_many(seq):
 r=[F(0)]
 for a in seq:r=poly_add(r,a)
 return r
def sample(r,x):
 nu=r['nu_critical']*x;H=r['P']-nu*r['A2'];Hp=polyval(r['Hprime_poly'],nu);assert H>0
 curv={k:polyval(v,nu) for k,v in r['curvature_polys'].items()}
 return dict(meta=r['meta'],x=x,nu=nu,Z0=r['Z0'],H=H,Hp=Hp,Pprime_def=r['source_def'],Pprime_iso=r['source_iso'],Pprime_aniso=r['source_aniso'],Pprime_visc=nu*r['source_visc_per_nu'],**curv)
def generate():
 for abc,h,u,P,A2 in genfield():
  N=conv(u);yield dict(family='prior84',abc=abc,h=h),u,N,P,A2
 rng=random.Random(20261225);ks=[(1,0,0),(0,1,1),(1,1,1),(0,0,1),(1,0,1)]
 # 48 seeded randomized genuine 3D shapes, no tuning by signs
 for j in range(48):
  u={}
  for k in ks:
   a=cross(k,tuple(rng.randint(-2,2) for _ in range(3)));b=cross(k,tuple(rng.randint(-2,2) for _ in range(3)))
   v=tuple((F(a0),F(b0)) for a0,b0 in zip(a,b));u[k]=v;u[tuple(-x for x in k)]=tuple((x,-y) for x,y in v)
  sh=shape_generic(u)
  if sh:
   u,N,P,A2=sh;yield dict(family='random48',id=j,coeff=[(k,v) for k,v in sorted(u.items())]),u,N,P,A2
def strict(r):return r['H']>0 and r['Hp']>0
def both(r):return strict(r) and r['iso_total']>0 and r['aniso_total']>0
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--out');x=ap.parse_args();rows=[];fields=[]
 for meta,u,N,P,A2 in generate():
  r=audit_shape(u,N,P,A2,meta);fields.append(r)
  for a in map(F,('1/1000','1/100','1/10','1/2','9/10','99/100')):rows.append(sample(r,a))
 queries={
 'positive_H_Hprime_both_pressure_curvatures_positive':both,
 'positive_H_Hprime_pressure_total_curvature_positive':lambda r:strict(r) and r['pressure_total']>0,
 'positive_H_Hprime_both_pressure_curvatures_negative':lambda r:strict(r) and r['iso_total']<0 and r['aniso_total']<0,
 'positive_H_Hprime_iso_positive_aniso_negative':lambda r:strict(r) and r['iso_total']>0 and r['aniso_total']<0,
 'positive_H_Hprime_iso_negative_aniso_positive':lambda r:strict(r) and r['iso_total']<0 and r['aniso_total']>0,
 'positive_H_Hprime_Hsecond_positive':lambda r:strict(r) and r['Hsecond']>0,
 'positive_H_Hprime_both_pressure_curvatures_and_Hsecond_positive':lambda r:both(r) and r['Hsecond']>0,
 'positive_H_Hprime_both_pressure_sources_positive':lambda r:strict(r) and r['Pprime_iso']>0 and r['Pprime_aniso']>0,
 }
 print('FIELDS',len(fields),'ROWS',len(rows),'STRICT',sum(strict(r) for r in rows),flush=True)
 for name,q in queries.items():
  g=[r for r in rows if q(r)]
  print('PANEL',json.dumps({'query':name,'qualifying':len(g),'prior':sum(r['meta']['family']=='prior84' for r in g),'random':sum(r['meta']['family']=='random48' for r in g),'total':len(rows),'first':portable(g[0]) if g else None}),flush=True)
 # exact continuous ν if both pressure derivatives affine positive at endpoints and H′ positive over full interval
 ranges=[]
 for r in fields:
  n=r['nu_critical'];i=r['curvature_polys']['iso_total'];a=r['curvature_polys']['aniso_total']
  if min(polyval(i,F(0)),polyval(i,n))>0 and min(polyval(a,F(0)),polyval(a,n))>0 and interval_poly(r['Hprime_poly'],F(0),n)[0]>0:ranges.append(r)
 print('ALL_NU_BOTH_POSITIVE',len(ranges),flush=True)
 if ranges:print('RANGE_FIRST',json.dumps(portable(ranges[0])),flush=True)
 for name,k in [('maximum_min_both',lambda r:min(r['iso_total'],r['aniso_total'])),('maximum_pressure_curvature',lambda r:r['pressure_total'])]:
  g=[r for r in rows if strict(r)];print('BEST',json.dumps({'key':name,'row':portable(max(g,key=k))}),flush=True)
 if not x.out:return
 o=pathlib.Path(x.out);o.mkdir(parents=True,exist_ok=True)
 (o/'rational_catalog.json').write_text(json.dumps(portable(rows),indent=2));(o/'continuous_viscosity_algebra.json').write_text(json.dumps(portable(fields),indent=2));(o/'full_interval_both_positive.json').write_text(json.dumps(portable(ranges),indent=2))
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
   r=rows[chosen[0]-1];meta=r['meta']
   if meta['family']=='prior84':u,N0,P,A2=shape(tuple(meta['abc']),meta['h'])
   else:
    u={tuple(k):v for k,v in meta['coeff']};u,N0,P,A2=shape_generic(u)
   w=sample(audit_shape(u,N0,P,A2,meta),r['x']);assert q(w)
   info['witness']=portable(w);(o/(name+'.witness.json')).write_text(json.dumps(portable(w),indent=2))
  print('CORE_RESULT',json.dumps(info),flush=True)
if __name__=='__main__':main()

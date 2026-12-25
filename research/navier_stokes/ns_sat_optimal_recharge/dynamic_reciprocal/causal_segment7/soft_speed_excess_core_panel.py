import itertools as it, fractions, json, pathlib, subprocess, sys, argparse, hashlib
F=fractions.Fraction
Z=(F(0),F(0)); I=(F(0),F(1))
def add(a,b):return(a[0]+b[0],a[1]+b[1])
def mul(a,b):return(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def scl(a,c):return(a[0]*c,a[1]*c)
def sums(a):
 r=Z
 for v in a:r=add(r,v)
 return r
def dotk(k,u):return sums(scl(a,b) for a,b in zip(u,k))
def coeff(a,b,c):return {0:(F(a),F(0)),1:(F(b,2),F(-c,2)),-1:(F(b,2),F(c,2))}
def field(f,g):
 u={}
 for axis,A in [(1,f),(2,g)]:
  for m,C in A.items():
   for sign in (-1,1):
    k=[m,0,0];k[axis]=sign
    v=[scl(C,F(1,2)),Z,Z];v[axis]=scl(C,F(-m*sign,2))
    if any(x!=Z for x in v):u[tuple(k)]=tuple(v)
 assert all(dotk(k,v)==Z for k,v in u.items())
 return u
def pressure(u):
 q={}
 for k,U in u.items():
  for l,V in u.items():
   m=tuple(a+b for a,b in zip(k,l));v=scl(mul(dotk(k,V),dotk(l,U)),-1)
   q[m]=add(q.get(m,Z),v)
 assert q.get((0,0,0),Z)==Z
 return {k:scl(v,F(1,sum(x*x for x in k))) for k,v in q.items() if any(k)}
def phase(m,quarter):return [(F(1),F(0)),I,(F(-1),F(0)),(F(0),F(-1))][(m*quarter)%4]
def pgrad(p,j):
 out=[sums(mul(mul(scl(I,k[i]),v),phase(k[0],j)) for k,v in p.items()) for i in range(3)]
 assert all(v[1]==0 for v in out) and out[1]==Z and out[2]==Z
 return out[0][0]
def p1_independent(f,g,j):
 def diff(a,n=1):return {k:mul(v,scl(I,k)) if n==1 else scl(v,-k*k) for k,v in a.items()}
 def product(a,b):
  r={}
  for k,v in a.items():
   for l,w in b.items():r[k+l]=add(r.get(k+l,Z),mul(v,w))
  return r
 def combine(*args):
  r={}
  for a,c in args:
   for k,v in a.items():r[k]=add(r.get(k,Z),scl(v,c))
  return r
 fp,gp=diff(f),diff(g)
 A,B,C,D=product(fp,fp),product(f,diff(f,2)),product(gp,gp),product(g,diff(g,2))
 qs=[(0,combine((A,1),(B,1),(C,1),(D,1))),(4,combine((A,1),(B,-1))),(4,combine((C,1),(D,-1))),(2,combine((product(fp,gp),2)))]
 out=sums(mul(mul(scl(I,F(k,k*k+n)),v),phase(k,j)) for n,q in qs for k,v in q.items() if k*k+n)
 assert out[1]==0
 return out[0]
def radial(r,W,component):
 # coefficient m, m', m'' in f(u)=m(|u|)u, exact rational
 if component=='full':return r,F(1),F(0)
 cap=W*r/(W+r);cp=W*W/(W+r)**2;cpp=-2*W*W/(W+r)**3
 if component=='cap':return cap,cp,cpp
 return r-cap,1-cp,-cpp
def component(R,S,pu,pv,as_,bs,au,av,lapU,lapV,nu,W,which):
 q=R-S;K=F(13,4)
 m,mp,mpp=radial(R,W,which);n,np,npp=radial(S,W,which)
 h=R*m-S*n
 ju=m+R*mp;jv=n+S*np
 lamu=[ju,m,m];lamv=[jv,n,n]
 curvu=[2*mp+R*mpp,mp,mp];curvv=[2*np+S*npp,np,np]
 kis=[K,F(1,4),F(1,4)]
 Gamma=sum(K*q*(ku*a*a-kv*b*b) for ku,kv,a,b in zip(curvu,curvv,as_,bs))
 G=sum(2*ki*(du*a-dv*b)*(a-b) for ki,du,dv,a,b in zip(kis,lamu,lamv,as_,bs))+Gamma
 loss=sum(ki*(du-dv)**2*F((a+b)**2,4)/(du+dv) for ki,du,dv,a,b in zip(kis,lamu,lamv,as_,bs))
 square=G-Gamma+loss
 assert square>=0
 P=-K*((ju*pu-jv*pv)*q+h*(pu-pv))
 V=-nu*G;Vrem=-nu*(Gamma-loss)
 Vforce=nu*K*((ju*lapU-jv*lapV)*q+h*(lapU-lapV))
 A=P+Vforce
 dstock=(ju*au-jv*av)*q+h*(au-av)
 assert K*dstock==A
 Cpi=-6*q*K*h*q;Cmasterpi=-6*q*F(5,4)*h*q
 stock=K*h*q;assert stock>=0 and h*q>=0
 # scaled local rates pi*rho³; bound 3<pi<22/7
 def interval(a,b):return min(3*a,F(22,7)*a)+b,max(3*a,F(22,7)*a)+b
 Dlo,Dhi=interval(A,Cpi)
 rawlo,rawhi=interval(P+V,Cpi)
 ml,mh=interval(P+Vrem,Cmasterpi)
 return dict(stock=stock,H=h,P=P,G=G,V=V,Gamma=Gamma,loss=loss,square=square,Vrem=Vrem,Vforce=Vforce,A=A,dstock=dstock,Cpi=Cpi,Cmasterpi=Cmasterpi,Dlo=Dlo,Dhi=Dhi,rawlo=rawlo,rawhi=rawhi,masterlo=ml,masterhi=mh)
def metrics(abc,nu,W):
 b,c,e,f=abc; Fm=coeff(2,b,c);Gm=coeff(2,e,f);u=field(Fm,Gm);p=pressure(u)
 pu,pv=pgrad(p,1),pgrad(p,0)
 assert pu==p1_independent(Fm,Gm,1) and pv==p1_independent(Fm,Gm,0)
 # no active output triad: projection preserves wave vector. Verify no sum in active support.
 assert not any(tuple(a+b for a,b in zip(k,l)) in u for k in u for l in u)
 A2=sum(sum(k0*k0 for k0 in k)**2*sum(v[0]**2+v[1]**2 for v in U) for k,U in u.items())
 Zd=-2*nu*A2;assert Zd<0
 R,S=F(4+c+f),F(4+b+e)
 as_=(-b-e,b,e);bs=(c+f,-c,-f)
 lu,lv=-(c+f)-R,-(b+e)-S
 au,av=-pu+nu*lu,-pv+nu*lv
 full,cap,ex=(component(R,S,pu,pv,as_,bs,au,av,lu,lv,nu,W,t) for t in ['full','cap','ex'])
 for key in ['stock','H','P','G','V','Gamma','Vforce','A','dstock','Cpi','Cmasterpi']:
  assert cap[key]+ex[key]==full[key],(abc,nu,W,key)
 assert cap['loss']+ex['loss']-full['loss']==cap['square']+ex['square']-full['square']>=0
 assert cap['Vrem']+ex['Vrem']-full['Vrem']==nu*(cap['loss']+ex['loss']-full['loss'])
 Bcoef=lambda r:W*r*r/(r+W)**2
 transfer=F(13,4)*(R*Bcoef(R)-S*Bcoef(S))*(R-S)
 assert transfer>=0
 rank=any(k[0] and k[1] for k in u) and any(k[0] and k[2] for k in u)
 compress=R<S
 row=dict(abc=abc,nu=str(nu),W=str(W),R=str(R),S=str(S),q=str(R-S),pU=str(pu),pV=str(pv),du=str(au),dv=str(av),Zd_norm=str(Zd),rank3=rank,modes=len(u),p_modes=len(p),compression=compress,both_speeds_decline=au<0 and av<0,both_above_cap=R>W and S>W,gap_shrinks=(R-S)*(au-av)<0,ex_unweighted_grows=ex['dstock']>0,ex_unweighted_declines=ex['dstock']<0,ex_material_grows=ex['Dlo']>0,ex_material_declines=ex['Dhi']<0,pressure_negative=ex['P']<0,pressure_positive=ex['P']>0,force_visc_negative=ex['Vforce']<0,force_visc_positive=ex['Vforce']>0,visc_negative=ex['V']<0,visc_positive=ex['V']>0,mixed_positive=ex['Vrem']>0,mixed_negative=ex['Vrem']<0,raw_positive=ex['rawlo']>0,raw_negative=ex['rawhi']<0,master_positive=ex['masterlo']>0,master_negative=ex['masterhi']<0,
 transfer_coefficient=str(transfer),ex={k:str(v) for k,v in ex.items()},cap={k:str(v) for k,v in cap.items()},full={k:str(v) for k,v in full.items()})
 return row
def main():
 a=argparse.ArgumentParser();a.add_argument('--out');x=a.parse_args()
 rows=[metrics(abc,nu,W) for abc in it.product(range(-1,2),repeat=4) for nu in (F(1,10),F(1)) for W in map(F,(1,2,4,8))]
 queries={
 'physical_excess_grows_both_speeds_decline':lambda r:r['rank3'] and r['compression'] and r['both_above_cap'] and r['both_speeds_decline'] and r['ex_material_grows'],
 'unweighted_excess_grows_both_speeds_decline':lambda r:r['rank3'] and r['compression'] and r['both_above_cap'] and r['both_speeds_decline'] and r['ex_unweighted_grows'],
 'physical_excess_grows_when_unweighted_shrinks':lambda r:r['rank3'] and r['compression'] and r['both_above_cap'] and r['both_speeds_decline'] and r['ex_unweighted_declines'] and r['ex_material_grows'],
 'raw_excess_positive_both_losses':lambda r:r['rank3'] and r['compression'] and r['both_above_cap'] and r['pressure_negative'] and r['visc_negative'] and r['raw_positive'],
 'master_excess_all3_positive':lambda r:r['rank3'] and r['compression'] and r['both_above_cap'] and r['pressure_positive'] and r['mixed_positive'] and r['master_positive'],
 'master_excess_negative_pressure_positive_sum':lambda r:r['rank3'] and r['compression'] and r['both_above_cap'] and r['pressure_negative'] and r['master_positive'],
 'master_excess_both_losses_positive_sum':lambda r:r['rank3'] and r['compression'] and r['both_above_cap'] and r['pressure_negative'] and r['mixed_negative'] and r['master_positive'],
 'unweighted_excess_grows_despite_shrinking_gap_ctrl':lambda r:r['rank3'] and r['compression'] and r['both_above_cap'] and r['both_speeds_decline'] and r['gap_shrinks'] and r['ex_unweighted_grows'],
 'master_excess_negative_sum':lambda r:r['rank3'] and r['compression'] and r['both_above_cap'] and r['master_negative'],
 }
 def slim(r):
  if not r:return None
  return {k:v for k,v in r.items() if k not in ['full','cap']}
 for name,query in queries.items():
  good=[i+1 for i,r in enumerate(rows) if query(r)]
  print('PANEL',json.dumps({'query':name,'qualifying':len(good),'total':len(rows),'first':slim(rows[good[0]-1]) if good else None}),flush=True)
 if not x.out:return
 out=pathlib.Path(x.out);out.mkdir(parents=True,exist_ok=True)
 (out/'rational_catalog.json').write_text(json.dumps(rows,indent=2))
 CORE=pathlib.Path('runtime/core/run.py');assert CORE.is_file()
 n=len(rows);bits=(n-1).bit_length();N=n+bits
 # one-hot exact row selector, binary index only for linear-size unique-selection clauses
 domain=[tuple(range(1,n+1))]
 for i in range(1,n+1):
  domain.extend((-i,(n+j+1)*(1 if ((i-1)>>j)&1 else -1)) for j in range(bits))
 for name,query in queries.items():
  good=[i+1 for i,r in enumerate(rows) if query(r)]
  clauses=domain+[(-i,) for i in range(1,n+1) if i not in good]
  # independent full one-hot audit of every row: one positive row and exact index, all other row bits negative
  for i in range(1,n+1):
   vals={i}|{-j for j in range(1,n+1) if j!=i}|{(n+j+1)*(1 if ((i-1)>>j)&1 else -1) for j in range(bits)}
   assert all(any(v in vals for v in c) for c in clauses)==(i in good)
  cnf=out/(name+'.cnf');cert=out/(name+'.cert')
  cnf.write_text(f'p cnf {N} {len(clauses)}\n'+''.join(' '.join(map(str,c))+' 0\n' for c in clauses))
  result=subprocess.run([sys.executable,str(CORE),str(cnf),str(cert),'--seconds','10','--audit-seconds','20','--mode','default'],text=True,capture_output=True,timeout=40)
  (out/(name+'.core.json')).write_text(result.stdout);(out/(name+'.stderr')).write_text(result.stderr)
  ans=json.loads(result.stdout);assert result.returncode==0 and ans['status']==('SAT' if good else 'UNSAT'),(name,result.stdout,result.stderr)
  info={'query':name,'qualifying':len(good),'status':ans['status'],'native':ans,'cnf_sha256':hashlib.sha256(cnf.read_bytes()).hexdigest(),'certificate_sha256':hashlib.sha256(cert.read_bytes()).hexdigest()}
  if good:
   ss=cert.read_text().split();assert ss[0]=='v';vals={int(s) for s in ss[1:] if int(s)}
   assert all((i in vals)!=(-i in vals) for i in range(1,N+1));assert all(any(v in vals for v in c) for c in clauses)
   chosen=[i for i in vals if 0<i<=n];assert len(chosen)==1 and chosen[0] in good
   r=rows[chosen[0]-1];w=metrics(tuple(r['abc']),F(r['nu']),F(r['W']));assert query(w)
   (out/(name+'.witness.json')).write_text(json.dumps(w,indent=2));info['witness']=slim(w)
  print('CORE_RESULT',json.dumps(info),flush=True)
if __name__=='__main__':main()

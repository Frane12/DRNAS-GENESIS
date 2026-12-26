from coupled_pressure_curvature_core import *
def hg_tangencies():
 hrows=[]
 for abc,h,u,P,A2 in genfield():
  R,U=base_parts(abc,h);n=R['nu_critical'];hp=R['pdef']+R['ppress']+n*(R['pvisc1']-R['dnonlin'])-n*n*R['dvisc']
  hrows.append(dict(abc=abc,h=h,nu=n,Hprime=hp,Z0=R['Z0'],pdef=R['pdef'],ppress=R['ppress']))
 print('HTOTAL',len(hrows),sum(r['Hprime']>0 for r in hrows),sum(r['Hprime']<0 for r in hrows),sum(r['Hprime']==0 for r in hrows),flush=True)
 print('HNEAR',json.dumps(portable(min(hrows,key=lambda r:abs(r['Hprime'])/r['Z0']**2))),flush=True)
 # actual material gradient stationary roots across prior 28 closing productive fields, all 15 pair geometries
 grows=[]
 for abc,h,nmax in choose_data():
  u,N,P,A2=shape(abc,h);p=pressure(u);CACHE.clear();w0=flow_tangent(u,N,p,F(0));w1=lap_vec(u);pt0=pressure_t(u,w0);pt1=pressure_t(u,w1)
  def ep(x):
   E=material_endpoint(u,p,x,F(0));G,L,A=E['G'],E['lap'],E['DG'];U=E['u']
   DK0=mc(K_at(pt0,x),sum_mat(mx(K_at(p,x,(m,)),U[m]) for m in range(3)));DK1=K_at(pt1,x)
   DL0=mc(lapG(w0,x),sum_mat(mx(lapG(u,x,(m,)),U[m]) for m in range(3)));DL1=lapG(w1,x)
   DD0=ms(mx(mc(matrixprod(A,G),matrixprod(G,A)),F(-1)),DK0)
   DD1=mc(ms(mx(mc(matrixprod(L,G),matrixprod(G,L)),F(-1)),DK1),DL0)
   return E,DD0,DD1,DL1
  epmap={x:ep(x) for x in set(z for xy in angles() for z in xy)}
  for x,y in angles():
   U,a,b,c=epmap[x];V,d,e,f=epmap[y]
   R=row(abc,h,P,A2,F(0),x,y,U,V);T,A,L=R['T'],R['DT'],ms(U['lap'],V['lap']);k=R['Gamma_prime'];v=frob(T,L)
   if not v:continue
   nu=-k/v
   if nu<=0:continue
   coeff=[frob(A,A)+frob(T,ms(a,d)),2*frob(A,L)+frob(T,ms(b,e)),frob(L,L)+frob(T,ms(c,f))]
   q=polyval(coeff,nu);H=P-nu*A2
   grows.append(dict(abc=abc,h=h,x=x,y=y,nu=nu,H=H,Gamma=R['Gamma'],curvature=q,coeff=coeff,self=R['self_prod'],pressure=R['pressure'],visc=nu*v,net=R['Gamma_prime']+nu*v))
 print('GTOTAL',len(grows),'positiveH',sum(r['H']>0 for r in grows),'positiveH curvature+',sum(r['H']>0 and r['curvature']>0 for r in grows),'negative',sum(r['H']>0 and r['curvature']<0 for r in grows),'zero',sum(r['curvature']==0 for r in grows),'bothfeed',sum(r['pressure']>0 and r['visc']>0 for r in grows),flush=True)
 gt=[r for r in grows if r['H']>0]
 for name,g in [('nearest_all',grows),('nearest_H_positive',gt),('bothfeed',[r for r in grows if r['pressure']>0 and r['visc']>0])]:
  if g:print('GNEAR',name,json.dumps(portable(min(g,key=lambda r:abs(r['curvature'])/(1+r['Gamma']**2)))),flush=True)
if __name__=='__main__':hg_tangencies()

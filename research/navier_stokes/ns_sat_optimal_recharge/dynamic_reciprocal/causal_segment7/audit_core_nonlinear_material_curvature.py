"""Exact rational material-jet regressions: no numerical differencing.
Expected table in CORE-NONLINEAR-MATERIAL-FEEDBACK-CURVATURE.md.
Periodic full NS exact solutions; R3 strict sign localization proved in the note."""
from fractions import Fraction as F
from math import factorial
# Shear test by direct spectral moment summation.
rows=[
(1,1,["528691/737280","-102911/1105920","38359/2580480","-19771/10321920","12011/92897280"]),
(1,-1,["17623/24576","-10291/110592","2131/143360","-659/344064","1201/9289728"]),
(-1,1,["176177/245760","-34253/368640","4247/286720","-6553/3440640","3977/30965760"]),
(-1,-1,["52853/73728","-51379/552960","19111/1290240","-9829/5160960","1193/9289728"])]
for s,t,cs in rows:
 g=[sum(2*j*F(c)*(-j*j)**k for j,c in zip([1,3,5,7,9],cs)) for k in range(5)]
 assert g==[1,1,0,s,t-4*s]
 print("heat:",s,t,g)
# factorial-scaled Taylor polynomial arithmetic over exact rationals.
def z(): return [F(0)]*4
def cp(x): return [F(x),F(0),F(0),F(0)]
def add(a,b): return [x+y for x,y in zip(a,b)]
def neg(a): return [-x for x in a]
def sub(a,b): return add(a,neg(b))
def mul(a,b): return [sum(a[j]*b[i-j] for j in range(i+1)) for i in range(4)]
def sc(a,x): return [v*x for v in a]
def sm(xs):
 out=z()
 for x in xs: out=add(out,x)
 return out
ex=[F(1),F(-1),F(1,2),F(-1,6)]
ss=[0,1,0,-1]; cc=[1,0,-1,0]
def vel(s,c): return [add(s[2],c[1]),add(s[0],c[2]),add(s[1],c[0])]
def endpoint(pos,eps):
 s=[cp(ss[i]) for i in pos]; c=[cp(cc[i]) for i in pos]
 for k in range(3):
  v=vel(s,c)
  ds=[sc(mul(mul(c[i],ex),v[i]),eps) for i in range(3)]
  dc=[sc(mul(mul(s[i],ex),v[i]),-eps) for i in range(3)]
  for i in range(3):
   s[i][k+1]=ds[i][k]/(k+1);c[i][k+1]=dc[i][k]/(k+1)
 v=vel(s,c)
 g=[[z(),neg(s[1]),c[2]],[c[0],z(),neg(s[2])],[neg(s[0]),c[1],z()]]
 p=[[neg(sm([mul(row[i],row[j]) for row in g])) for j in range(3)] for i in range(3)]
 p[0][0]=add(p[0][0],add(mul(v[1],s[0]),mul(v[2],c[0])))
 p[1][1]=add(p[1][1],add(mul(v[0],c[1]),mul(v[2],s[1])))
 p[2][2]=add(p[2][2],add(mul(v[0],s[2]),mul(v[1],c[2])))
 g2=[[sm([mul(g[i][k],g[k][j]) for k in range(3)]) for j in range(3)] for i in range(3)]
 return g,p,g2
def abc(eps,pos):
 a,ap,ag2=endpoint((0,0,0),eps); b,bp,bg2=endpoint(pos,eps)
 T=[[sub(a[i][j],b[i][j]) for j in range(3)] for i in range(3)]
 def con(p,q): return sm([mul(T[i][j],sub(p[i][j],q[i][j])) for i in range(3) for j in range(3)])
 e3=mul(mul(ex,ex),ex)
 P=sc(mul(e3,con(ap,bp)),-eps**3); S=sc(mul(e3,con(ag2,bg2)),-eps**3)
 V=sc(mul(mul(ex,ex),sm([mul(x,x) for row in T for x in row])),-eps**2)
 return [[v*factorial(k) for k,v in enumerate(row)] for row in [P,S,V]]
expected=[{"eps":"1/100","p":["1/1000000","-151/50000000","91399/10000000000","-3467347/125000000000"],"self":["1/1000000","-297/100000000","87897/10000000000","-25886439/1000000000000"],"visc":["-3/5000","299/250000","-119001/50000000","2952613/625000000"]},{"eps":"-1/100","p":["-1/1000000","149/50000000","-88599/10000000000","3282353/125000000000"],"self":["-1/1000000","303/100000000","-92097/10000000000","28106361/1000000000000"],"visc":["-3/5000","301/250000","-121001/50000000","761903/156250000"]},{"eps":"1/100","p":["1/1000000","-3/1000000","89987/10000000000","-843263/31250000000"],"self":["-1/1000000","301/100000000","-90693/10000000000","27361617/1000000000000"],"visc":["-1/5000","1/2500","-40001/50000000","4000453/2500000000"]},{"eps":"-1/100","p":["-1/1000000","3/1000000","-89987/10000000000","421631/15625000000"],"self":["1/1000000","-299/100000000","89293/10000000000","-26621583/1000000000000"],"visc":["-1/5000","1/2500","-40001/50000000","4000447/2500000000"]}]
for i,e in enumerate(expected):
 pos=(0,3,2) if i<2 else (0,0,1)
 actual=abc(F(e["eps"]),pos)
 assert actual==[[F(x) for x in e[k]] for k in ["p","self","visc"]]
 print("ABC",pos,e["eps"],[[str(x) for x in row] for row in actual])

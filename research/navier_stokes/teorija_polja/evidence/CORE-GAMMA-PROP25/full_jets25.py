"""Exact untruncated initial Fourier jets and curvature defect. Not a time integration."""
import prop25 as m
from pathlib import Path
import json
HERE=Path(__file__).parent
u=m.initial24(); nu=m.Q(307194167423129,40651259904000000)
def full(a,b):return m.add(m.conv(a,b),m.conv(a,b,'outside'))
f=m.add(full(u,u),m.visc(u,nu));g=m.add(full(f,u),full(u,f),m.visc(f,nu));j=m.add(full(g,u),m.scale(full(f,f),2),full(u,g),m.visc(g,nu))
def ej(P):return [m.inner(u,u,P)/2,m.inner(u,f,P),m.inner(f,f,P)+m.inner(u,g,P),3*m.inner(f,g,P)+m.inner(u,j,P)]
B,F=ej(m.V),ej(m.W);q=[F[0]/B[0]]
for n in range(1,4):q.append((F[n]-sum(m.comb(n,i)*q[i]*B[n-i] for i in range(n)))/B[0])
gal=m.jets(u,nu)[3]
assert q[:2]==gal[:2] and gal[2]<0<q[2]
for a in (u,f,g,j):
    assert all(m.dot(k,v)==0 and a.get(tuple(-x for x in k))==tuple(-x for x in v) for k,v in a.items())
fh=m.conv(u,u,'outside')
P=lambda k:m.W(k)-q[0]*m.V(k)
a=m.inner(fh,fh,P)/B[0]
b=m.inner(u,m.add(full(fh,u),full(u,fh)),P)/B[0]
assert a+b==q[2]-gal[2]
r=dict(scope='exact initial full untruncated periodic PDE jets on finite Fourier datum; local derivatives only, no future PDE enclosure',nu=nu,support_counts=[len(u),len(f),len(g),len(j)],q_galerkin=gal,q_full=q,delta=[x-y for x,y in zip(q,gal)],curvature_defect=dict(direct_tail=a,return_to_retained=b,sum=a+b))
(HERE/'full_initial_jets.json').write_text(json.dumps(m.encode(r),indent=2))
print('supports',r['support_counts'],'full jets',list(map(float,q)),'tail curvature pieces',float(a),float(b))

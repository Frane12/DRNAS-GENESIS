import json,sys,hashlib
from fractions import Fraction as F
import numpy as np
from pathlib import Path
LD=np.longdouble
assert np.finfo(LD).nmant>=63
root=Path(__file__).parent
doc=json.loads((root/'core512_f4.json').read_text())
rows=doc if isinstance(doc,list) else next(doc[k] for k in ('fields','cases','candidates','seeds') if k in doc)
row=next(r for r in rows if r['id']=='near_laplacian_gram_00')
modes=row['exact_modes']
def cross(k,v,i):
    a,b=(i+1)%3,(i+2)%3
    return (k[a]*v[b][0]-k[b]*v[a][0],k[a]*v[b][1]-k[b]*v[a][1])
def mul(v,k):return (v[0]*k,v[1]*k)
def ii(v):return (-v[1],v[0])
def lc(v):return abs(v[0])+abs(v[1])
def ld(f):return LD(str(f.numerator))/LD(str(f.denominator))
allw=[]
for k,v in modes:
    v=[[F(x) for x in z] for z in v]
    w=[ii(cross(k,v,i)) for i in range(3)]
    d=[mul(ii(w[i]),k[j]) for i in range(3) for j in range(3)]
    h=[mul(w[i],-k[j]*k[l]) for i in range(3) for j in range(3) for l in range(3)]
    allw.append((k,w+d+h))
Z=sum(sum(x*x+y*y for x,y in a[:3]) for k,a in allw)
W,G,H=[sum(sum(lc(a[j]) for k,a in allw)**2 for j in range(lo,hi)) for lo,hi in [(0,3),(3,12),(12,39)]]
assert W<1 and G<1 and H<1 and Z>F(4,25) and W/Z<F(21,4)
q=F(81,100); S=F(9,16); a=F(43,16); m=171; N=350
d1=2*q**(m+1)/(S*(1-q))
d2=2*q**(m+1)*(a/(S**3*(1-q))+((m+1)-m*q)/(S**2*(1-q)**2))
err=8*F(1,10000)*((235+157)*d1+977*d2)
assert err<F(1,10**12) and N>2*m+6
# exact rational mode bounds and analytic quadrature error; no transcendental lib.
pi=LD("3.141592653589793238462643383279502884")
def trig(j):
    x=LD(2)*pi*LD(j if j<=N//2 else j-N)/LD(N)
    x2=x*x
    v=LD(1); c=v; w=x; s=w
    for n in range(1,31):
        v=-v*x2/LD((2*n-1)*(2*n)); c+=v
        w=-w*x2/LD((2*n)*(2*n+1)); s+=w
    return c,s
tab=np.array([trig(j) for j in range(N)],dtype=LD)
yy,zz=np.indices((N,N))
pos=[]
for k,terms in allw:
    if next(x for x in k if x)!=abs(next(x for x in k if x)):continue
    co=np.array([[ld(2*x),ld(-2*y)] for x,y in terms],dtype=LD)
    pos.append((k,co))
zs=ld(Z); nu=LD('0.01'); eps=LD(1)/16
sums=np.zeros(2,dtype=LD)
for x in range(N):
    field=np.zeros((39,N,N),dtype=LD)
    for k,co in pos:
        phase=(k[0]*x+k[1]*yy+k[2]*zz)%N
        cs=tab[phase]
        field+=co[:,0,None,None]*cs[:,:,0]+co[:,1,None,None]*cs[:,:,1]
    w=field[:3]; dw=field[3:12].reshape(3,3,N,N)
    dd=field[12:].reshape(3,3,3,N,N)
    rho=np.sum(w*w,axis=0,dtype=LD)/zs
    d=np.sum(dw*dw,axis=(0,1),dtype=LD)/zs
    dr=2*np.sum(w[:,None]*dw,axis=0,dtype=LD)/zs
    lapw=sum(dd[:,j,j] for j in range(3))
    laprho=2*(d+np.sum(w*lapw,axis=0,dtype=LD)/zs)
    gd=2*np.sum(dw[:,:,None]*dd,axis=(0,1),dtype=LD)/zs
    r=rho+eps
    VA=4*nu*nu*d*(laprho/r-np.sum(dr*dr,axis=0,dtype=LD)/(r*r))
    VB=-4*nu*nu*np.sum(gd*dr,axis=0,dtype=LD)/r
    sums[0]+=np.sum(VA,dtype=LD); sums[1]+=np.sum(VB,dtype=LD)
sums/=LD(N**3)
# conservative arithmetic gate, justified in companion proof; does not certify all other terms.
out={'id':row['id'],'field_sha':row['field_sha'],'N':N,'m':m,'Z':str(Z),'W2':str(W),'G2':str(G),'H2':str(H),
'quadrature_difference_bound':str(err),'quadrature_difference_preview':float(err),'arithmetic_total_budget':5e-11,
'VA':str(sums[0]),'VB':str(sums[1]),'difference':str(sums[0]-sums[1]),'diagnosis_pass':bool(abs(sums[0]-sums[1])+LD('5.1e-11')<LD('1e-10'))}
print('CORE512_V3_REPRESENTATIVE '+json.dumps(out))
Path('core512_V3_representative.json').write_text(json.dumps(out,indent=2))

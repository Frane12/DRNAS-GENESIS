"""Independent exact streamed row checker for real instances of B.39/B.40.
Actual 96-coordinate global leaf from the pinned input budgets; a standalone
factorization in a deliberately independent two-node ordering. This is NOT the
authors' complete block-0 tree and does not prove B.41/B.44 globally."""
from fractions import Fraction as Q
import math,struct,hashlib,json
from pathlib import Path
P=Path('/tmp/ab2/raw/count');M=dict((n,h)for h,n in (s.split('  ',1)for s in Path('/tmp/ab2/manifest').read_text().splitlines()))
for n in ('cells.json','errors.json','block_options.json','final_parameters.json'):
 assert hashlib.sha256((P/n).read_bytes()).hexdigest()==M['count/'+n],n
J=lambda n:json.loads((P/n).read_text());E=J('errors.json');C={','.join(map(str,c['id'])):c for c in J('cells.json')['cells']};O=J('block_options.json')['blocks'][0]['options'];par=J('final_parameters.json')['par'];
assert set(C)==set(E['cells']);pi=Q(314159265358979,10**14)
f=lambda x:Q(float.fromhex(x)) if isinstance(x,str) and '0x' in x else Q(x)
f32=lambda x:Q(struct.unpack('f',struct.pack('f',float(x)))[0]);B=Z=Q(0)
for k,e in E['cells'].items():
 assert not e.get('pX');eb,ex,xd=(f(e.get(n,0))for n in ('eb','eX','xD'));tau=f(C[k]['taufac']);assert min(eb,ex,xd)>=0 and 0<tau<=1
 B+=f32(5*200*tau)*eb;Z+=ex/f32(.004)+xd/f32(.01)
cf=Q(O['c']);mu=Q(par['mu']);a=cf*mu**2/(4*pi)+B+Z/4;b=1/(4*pi*Q(par['t']))
def split_below(x):
 hi=float(x); lo=float(x-Q(hi));
 if Q(hi)+Q(lo)>x:lo=math.nextafter(lo,-math.inf)
 return Q(hi)+Q(lo)
k=int(par['k']);N=2*k;diag=[split_below(-a)]*k+[split_below(-b)]*k
p=Q(1,10**19);m=Q(1,2**100)
# Dyadic ceil of sqrt; exact via integer arithmetic, with explicit outward bound.
def sq_up(x,bits=120):
 t=x*2**(2*bits);v=math.isqrt(t.numerator//t.denominator);v+=int(Q(v*v)<t);y=Q(v,2**bits);assert y*y>=x and (y-Q(1,2**bits))**2<=x;return y

def verify_node(ids,pivot,H,source,child_V,K,V,Yplus,Yminus,ps,ms,ws,H0=lambda i,j:Q(0),K0=lambda i,j:Q(0)):
 """H/source/etc are row-accessors in local coordinate order. B.39 is tested
 by the stronger entrywise absolute-error sufficient condition. B.40 is
 evaluated row by row with exact fractions, never materializing a residual.
 Yplus,Yminus row values must be exact; all columns use the same local order.
 For general large nodes this is an expensive reference, not a GPU replacement."""
 n=len(ids);pivot=set(pivot);assert len(set(ids))==n
 assert all(ws[i]>0 and ms[i]>=0 for i in range(n));assert all(ps[i]>ms[i] for i in pivot)
 assert all(len(y)==n for y in Yplus+Yminus)
 worst=Q(0);min_gap=None
 for i in range(n):
  row=Q(0)
  for j in range(n):
   assert H(i,j)==H(j,i) and K(i,j)==K(j,i) and H0(i,j)>=0 and K0(i,j)>=0
   assert H0(i,j)==H0(j,i) and K0(i,j)==K0(j,i)
   hdiff=H(i,j)-source(i,j)-sum((q(i,j) for q in child_V),Q(0));assert abs(hdiff)<=H0(i,j),('B39 H',i,j)
   vdiff=V(i,j)-K(i,j)+(ms[i] if i==j and i not in pivot else 0);assert abs(vdiff)<=K0(i,j),('B39 V',i,j)
   r=H(i,j)-(ps[i] if i==j and i in pivot else 0)-sum((y[i]*y[j] for y in Yplus),Q(0))+sum((y[i]*y[j] for y in Yminus),Q(0))-K(i,j)
   row+=ws[j]*(abs(r)+H0(i,j)+K0(i,j))/ws[i]
  assert row<=ms[i],('B40',i,row,ms[i]);worst=max(worst,row)
  if i in pivot:min_gap=ps[i]-ms[i] if min_gap is None else min(min_gap,ps[i]-ms[i])
 return {'coordinate_count':n,'pivots':len(pivot),'positive_columns':len(Yplus),'negative_columns':len(Yminus),'max_row_exact':str(worst),'max_row':float(worst),'minimum_pivot_margin_exact':str(min_gap),'minimum_pivot_margin':float(min_gap)}
zero=lambda i,j:Q(0);D=lambda i,j:diag[i] if i==j else Q(0);remain=lambda i,j:diag[i] if i==j and i>=k else Q(0)
def node(first,last,H,source,children,K,V,size=N):
 piv=list(range(first,last));y=[];ps=[p if i in piv else Q(0) for i in range(size)];ms=[m if i in piv else Q(0) for i in range(size)];ws=[Q(1)]*size
 for i in piv:
  yi=[Q(0)]*size;yi[i]=sq_up(-H(i,i)+p);y.append(yi)
 return verify_node(list(range(size)),piv,H,source,children,K,V,[],y,ps,ms,ws),y,ps,ms,ws
r1,y1,ps1,ms1,ws1=node(0,k,D,D,[],remain,remain)
r2,y2,ps2,ms2,ws2=node(k,N,remain,zero,[remain],zero,zero)
# Deliberate one-coordinate corruption must fail either B39 identity or B40.
caught=[]
for label,change in [('assembly',lambda i,j:D(i,j)+(Q(1,10**15) if (i,j)==(0,0) else 0)),('signed_column',None)]:
 try:
  if change:verify_node(list(range(N)),range(k),change,D,[],remain,remain,[],y1,ps1,ms1,ws1)
  else:
   bad=[q[:]for q in y1];bad[0][0]+=Q(1,10**10);verify_node(list(range(N)),range(k),D,D,[],remain,remain,[],bad,ps1,ms1,ws1)
 except AssertionError as e:caught.append([label,str(e)[:160]])
assert len(caught)==2
out={'source':'actual global leaf diagonal H+L reconstructed exactly from pinned raw budget data and source formula','a':float(a),'b':float(b),'node_1_kappa_elimination':r1,'node_2_zeta_root':r2,'root_V_zero':True,'exact_child_transfer':'PASS','n_negative':N,'free_zeta_coordinates':k,'standalone_global_inertia_condition':'NOT SATISFIED as expected: isolated global leaf alone is negative definite; the actual full N includes cell and plane contributions','mutation_rejections':caught,'status':'exact B39/B40 two-node signed elimination of actual global leaf, not actual block0 or global certificate'}
Path('/tmp/ab2/b40_node_pilot.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))

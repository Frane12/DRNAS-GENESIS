"""Independent outward scalar replay of the archived UNIFIED48 H12 trace.
Uses previous published scalar inequalities, not a reconstruction of omitted Fourier modes.
Usage: python replay56.py audit49_16743435000.zip
"""
import json, hashlib, zipfile, sys
from pathlib import Path
from fractions import Fraction as F
from parent_audit import S, NU, H, CG, CP, CS, rt, transfer, k45
from collections import Counter
ZIP='b902e8a54b1e07354154d0557fe97b6ed786d23ae161d77d51712b1cdb2d68c1'
RAW='96c7c7f76be2250b6b5991a1b43273cbf46fbe62b01c457782458b4298da05b6'
def sha(b): return hashlib.sha256(b).hexdigest()
p=Path(sys.argv[1]); assert sha(p.read_bytes())==ZIP
with zipfile.ZipFile(p) as z:
    assert z.testzip() is None and len(z.namelist())==1
    raw=z.read(z.namelist()[0]); assert sha(raw)==RAW
j=json.loads(raw); n=j['parts']; assert n==16 and F(j['h'])==H and j['budget']==6144
rows=j['rows'];trace=j['trace']; assert len(trace)==1053 and len(rows)==66
assert all(x['end']==y['start'] for x,y in zip(rows,rows[1:]))
assert rows[0]['start']=='1519b11ea71239940b371530d73e72601a846a18bf633481e99b7b9d30598198'
assert len(j['support'])==len(set(map(tuple,j['support'])))==6144
support=set(map(tuple,j['support'])); assert all(tuple(-i for i in v) in support for v in support)

def coeff(row):
 c=row['cell'];g=min(F(c['g']),F(c['phase']['rate']));ell=min(CG*F(c['g']),F(c['phase']['rate']));m=min(F(c['m']),F(row['lap']['rate']));r0,r1,hc=map(F,(c['r0'],c['r1'],c['H']));return c,g,ell,m,r0,r1,hc

def sign(row,k,A,B,ell):
 r=row['rates'];m1,m2,m3,m4=map(F,r['M'])
 return F(r['zmax'][k])+F(r['dual'])+ell*(min(rt(m1)*B,2*rt(m2)*A)+B*B)+2*NU*min(rt(m3)*B,rt(m4)*A)+max(0,k45(B))*B*B

DT=H/n; a=b=F(0); fail=[]; mins=[None]*3; methods=Counter(); neg=0
for i,t in enumerate(trace):
 cell,k=divmod(i,n); assert [t['cell'],t['index']]==[cell+1,k+1]
 row=rows[cell];c,g,ell,m,r0,r1,hc=coeff(row)
 A,B,R,an,bn,hi=(F(t[x]) for x in ('A','B','R','a','b','hi'))
 assert min(a,b,A,B,R,an,bn)>=0 and A==max(a,an) and B==max(b,bn)<R
 if t['lam'] is None: sa=an-transfer(a,DT*(g-NU),DT*r0)
 else:
  L=t['lam'];cost=dict((l,F(v)) for l,v in c['dual'])[L];sa=an*an-transfer(a*a,2*DT*(g+NU*L),2*DT*cost)
 method=t['method'];methods[method]+=1
 if method=='norm': sb=bn-transfer(b,DT*(ell+k45(R)),DT*(hc*A+r1))
 elif method=='square': sb=bn*bn-transfer(b*b,2*DT*(ell+k45(R)),2*DT*(m*A*A+r1*R))
 else:
  assert method=='tangent'; delta,L,y=t['delta'],t['L'],F(t['y']); assert delta in (0,1) and L>=1 and y>0
  cc=CS if delta==0 else CP; mu=3*cc*R/(4*y);rem=NU-mu;assert rem>=0
  alpha=ell+cc*R*y**3/4+mu*delta-2*rem*L;force=(m+rem*L**2)*A*A+r1*R
  sb=bn*bn-transfer(b*b,2*DT*alpha,2*DT*force)
 sz=hi-sign(row,k,A,B,ell)
 for ix,val in enumerate((sa,sb,sz)):
  if val<0:fail.append([cell+1,k+1,ix,float(val)])
  mins[ix]=val if mins[ix] is None else min(mins[ix],val)
 if neg==i and hi<0:neg+=1
 a,b=an,bn
assert [a,b]==[F(j['terminal_a']),F(j['terminal_b'])] and F(neg,n)==F(j['negative'])
print('archived replay:',len(trace)*3,'checks; failures',len(fail),'min slacks',[float(x) for x in mins],flush=True)
assert not fail,fail[:5]
# Purely local refinement, starts at the already replayed endpoint of cell 63.
# Full-cell archived bounds, no interpolation of subcell rates. zmax uses the containing old subcell.
scale=10**22
def up(q):return F(-(-q.numerator*scale//q.denominator),scale)
def rs(q):return up(rt(q))
def trial(parts):
 assert parts%16==0
 start=trace[63*16-1];a,b=F(start['a']),F(start['b']);dt=H/parts
 accepted=0; signed_prefix=0; records=[]; neg_ok=True
 for cell in range(63,66):
  row=rows[cell];c,g,ell,m,r0,r1,hc=coeff(row)
  for k in range(parts):
   # Use lambda=0 dual estimate and comparison norm alternative; take minimum.
   cost=dict((l,F(v)) for l,v in c['dual'])[0]
   an=min(up(transfer(a,dt*(g-NU),dt*r0)),rs(transfer(a*a,2*dt*g,2*dt*cost)));A=max(a,an)
   R=up(b+F(1,10**12)); ok=False
   # Increasing R guesses; if R is a true strict bootstrap, accepted even if not optimal.
   for _ in range(100):
    theta=2*dt*(ell+k45(R))
    if theta>2:break
    sq=rs(transfer(b*b,theta,2*dt*(m*A*A+r1*R)))
    nm=up(transfer(b,dt*(ell+k45(R)),dt*(hc*A+r1)))
    bn=min(sq,nm);B=max(b,bn)
    if B<R:ok=True;break
    R=up(B+max(F(1,10**12),(B-b)/100))
   if not ok:
    return {'parts':parts,'through':str(F(63)+F(accepted,parts)),'signed_through':str(F(63)+F(signed_prefix,parts)),'failed':[cell+1,k+1],'terminal_b':float(b),'records':records}
   hi=sign(row,k//(parts//16),A,B,ell)
   if neg_ok and hi<0:signed_prefix+=1
   else:neg_ok=False
   a,b=an,bn;accepted+=1
  records.append({'cell':cell+1,'b':float(b),'a':float(a),'r1':float(r1),'outside2_over_r1_sq':float(F(c['outside2'])/r1**2)})
 return {'parts':parts,'through':str(F(63)+F(accepted,parts)),'signed_through':str(F(63)+F(signed_prefix,parts)),'failed':None,'terminal_b':float(b),'records':records}
results=[]
for parts in [16,64,256]:
 t=trial(parts);results.append(t);print('refinement',t,flush=True)
out={'scope':'conditional scalar archive replay; full Fourier residual and phase enclosure not rederived; no new DNS','zip_sha256':ZIP,'raw_sha256':RAW,'checks':3*len(trace),'failures':fail,'min_slacks':[float(v) for v in mins],'methods':dict(methods),'old_through':j['through'],'old_signed':j['negative'],'local_restart_after_cell':63,'old_cells':[{'cell':r['j'],'r1':float(F(r['cell']['r1'])),'outside2_over_r1_sq':float(F(r['cell']['outside2'])/F(r['cell']['r1'])**2),'terminal_b':float(F([t for t in trace if t['cell']==r['j']][-1]['b']))} for r in rows[62:66]],'refinements':results}
Path(__file__).with_name('h12_replay56.json').write_text(json.dumps(out,indent=2)+'\n')

"""NS63 search and proof recording: initial NS62 prefix, exact shear suffix."""
from fractions import Fraction as F
from . import ns60,ns61,ns62,ns_fourier as ns
from . import ns63_bootstrap as b, ns63_shear as s

def search(task,w,check):
 ref=ns60.recipe(w,F(1),F(1),F(0),'none',check)
 sh=s.shear_ref(ref)
 if not sh:
  return None,{'reason':'NO_FIRST_HARMONIC_SHEAR'}
 if ns60.direct_defect(sh,check):
  return None,{'reason':'SHEAR_DEFECT_NONZERO'}
 defect=ns60.direct_defect(ref,check)
 rows=ns62.rows(ref,defect,w,8,check)
 A=s.amp(sh); diff=ns.combine((1,ref),(-1,sh));x=F(0);prefix=[];attempts=[]
 for i,row in enumerate(rows):
  check()
  t,end,_,_=row
  if end is None:
   break
  if i%4==0 and F(1,32)<=t<=F(1,4):
   jump=b.val(diff,t); xnew=ns61.up(x+jump);tail,info=s.tail(A,xnew,t,check=check)
   attempts.append(dict(index=i,t=str(t),prefix_endpoint=str(x),jump=str(jump),new_endpoint=str(xnew),status='PASS' if tail is not None else 'UNKNOWN',suffix=info))
   if tail is not None:
    cert=dict(method='ns63-shear-switch-v1',task_sha256=ns61.digest(task),alpha='1',beta='1',refine=8,switch_index=i,shear_wave=[1,0,0],prefix=prefix,tail=tail,infinite=info,jump=str(jump),switch_bound=str(xnew),amplitude_upper=str(A))
    return cert,{'attempts':attempts,'prefix_intervals':len(prefix)}
  z=b.step(x,row,check)
  if z is None:break
  x,q,d,p=z;prefix.append(dict(t=str(t),end=str(end),cap=str(q),delta=str(d),peak=str(p),endpoint=str(x)))
 return None,{'attempts':attempts,'prefix_intervals':len(prefix)}

"""Separate exact checker; deliberately does not import YM generator."""
import re

def verify(t,c):
 if type(t) is not dict or set(t)!={'dimensions','factors','expected'}:return False
 d,f,w=t['dimensions'],t['factors'],t['expected']
 def vec(v,cap):return type(v) is list and len(v)==7 and all(type(z) is int and -cap<=z<=cap for z in v)
 if type(d) is not dict or not 1<=len(d)<=64 or not vec(w,1000):return False
 if any(not re.fullmatch('[A-Za-z][A-Za-z0-9_]{0,31}',k) or not vec(v,1000) for k,v in d.items()):return False
 if type(f) is not list or not 1<=len(f)<=64:return False
 out=[0]*7;seen=set()
 for pair in f:
  if type(pair) is not list or len(pair)!=2:return False
  name,power=pair
  if type(name) is not str or name not in d or name in seen or type(power) is not int or not 1<=abs(power)<=32:return False
  seen.add(name)
  for j,z in enumerate(d[name]):out[j]+=power*z
 return vec(c['vector'],2048000) and c['vector']==out and c['status']==('DIMENSION_MATCH' if out==w else 'DIMENSION_MISMATCH')

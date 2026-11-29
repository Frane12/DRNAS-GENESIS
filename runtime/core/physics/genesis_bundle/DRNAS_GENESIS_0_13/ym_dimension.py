"""YM127 bridge: exact monomial dimensions, not a physical-law verifier."""
import argparse,json,re
from pathlib import Path
from nhc import digest

def inputs(t):
 if type(t) is not dict or set(t)!={'dimensions','factors','expected'}:raise ValueError('task schema')
 ds=t['dimensions'];fs=t['factors'];target=t['expected']
 def vector(v):return type(v) is list and len(v)==7 and all(type(x) is int and abs(x)<=1000 for x in v)
 if type(ds) is not dict or not 1<=len(ds)<=64 or not all(re.fullmatch(r'[A-Za-z][A-Za-z0-9_]{0,31}',k) and vector(v) for k,v in ds.items()):raise ValueError('dimensions')
 if type(fs) is not list or not 1<=len(fs)<=64 or not vector(target):raise ValueError('factors/target')
 names=set()
 for f in fs:
  if type(f) is not list or len(f)!=2 or type(f[0]) is not str or f[0] not in ds or f[0] in names or type(f[1]) is not int or not 0<abs(f[1])<=32:raise ValueError('factor')
  names.add(f[0])
 return ds,fs,target

def run(t):
 ds,fs,target=inputs(t)
 result=[sum(ds[k][i]*e for k,e in fs) for i in range(7)]
 return {'task_sha256':digest(t),'status':'DIMENSION_MATCH' if result==target else 'DIMENSION_MISMATCH','vector':result}

def main():
 p=argparse.ArgumentParser();p.add_argument('task');p.add_argument('--seconds');p.add_argument('--budget');a=p.parse_args()
 try: print(json.dumps(run(json.loads(Path(a.task).read_text()))))
 except (ValueError,TypeError,KeyError,OverflowError):print('{"status":"UNKNOWN"}')
if __name__=='__main__':main()

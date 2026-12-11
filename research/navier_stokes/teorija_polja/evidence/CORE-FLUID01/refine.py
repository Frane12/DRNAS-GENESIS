"""Generate one finer full-residual reference from original GND11 case 4."""
import hashlib,json,os,sys
from pathlib import Path
import build_cases as b

level=int(sys.argv[1]);out=Path(sys.argv[2]);expected=sys.argv[3]
if not 1<=level<=2:raise ValueError('Reference level must be 1..2')
paths=[Path(b.__file__),Path(b.g.__file__)]
if hashlib.sha256(b''.join(p.read_bytes() for p in paths)).hexdigest()!=expected:raise ValueError('Generator source mismatch')
if hashlib.sha256(paths[1].read_bytes()).hexdigest()!=b.PIN:raise ValueError('Pinned GND11 source mismatch')
h=b.Q(1,20*2**level);r=b.g.run(b.Q(1,50),b.Q(1,5),h,4*2**level,1)
task=b.convert(r)
# Same canonical JSON as the Core request fingerprint.
digest=hashlib.sha256(json.dumps(task,sort_keys=True,separators=(',',':'),ensure_ascii=False,allow_nan=False).encode()).hexdigest()
out.parent.mkdir(parents=True,exist_ok=True)
tmp=out.with_suffix('.tmp');tmp.write_text(json.dumps({'generator_sha256':expected,'task_sha256':digest,'task':task,'reference':r},indent=2)+'\n');os.replace(tmp,out)

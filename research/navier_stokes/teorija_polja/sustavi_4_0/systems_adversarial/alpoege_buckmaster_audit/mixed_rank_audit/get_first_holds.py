from range import *
import json
from concurrent.futures import ThreadPoolExecutor
M={n:h for h,n in (s.split('  ',1)for s in Path('/tmp/ab2/manifest').read_text().splitlines())}
root=Path('/tmp/ab2/raw');root.mkdir(exist_ok=True)
def get(off,name,size):
 if name.startswith('alpha1/'):name=name[7:]
 full=root/name;full.parent.mkdir(parents=True,exist_ok=True)
 if full.exists() and hashlib.sha256(full.read_bytes()).hexdigest()==M[name]:return
 b=read(off+512,size);assert hashlib.sha256(b).hexdigest()==M[name],name;full.write_bytes(b);print('VERIFIED',name,size,flush=True)
files=[(7596544,'count/block_options.json',887),(7598080,'count/booking_rectangles.json',315946),(7915008,'count/cells.json',1253858),(30896128,'count/final_parameters.json',8279),(30905344,'count/hold_error_modes.json',36765)]
for f in files:get(*f)
off=30943744+span(8709620354)
for i in range(10):
 h=header(off);print('header',h,flush=True)
 if h[2]>500_000_000:break
 if h[2] and '/holds/' in h[1]:get(*h)
 off+=span(h[2])

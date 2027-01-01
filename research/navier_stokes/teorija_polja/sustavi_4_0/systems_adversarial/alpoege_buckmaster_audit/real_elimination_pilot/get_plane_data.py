from range import *
import concurrent.futures
M=dict((n,h)for h,n in (s.split('  ',1)for s in Path('/tmp/ab2/manifest').read_text().splitlines()))
files=[(66856313344,'count/plane_credit.npz',11515950),(66867830272,'count/plane_credit_rows.json',1501608),(66869332480,'count/ports/000/13_10_14.npz',19602368),(66856114688,'count/models/9_9_9.npz',197920)]
# direct hash-checked selected members. No executing external code.
def get(t):
 off,n,size=t;b=read(off+512,size);assert hashlib.sha256(b).hexdigest()==M[n];p=Path('/tmp/ab2/raw')/n;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(b);print('VERIFIED',n,size,flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as e:list(e.map(get,files))

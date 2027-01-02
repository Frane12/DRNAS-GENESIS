"""Dense chronological histories and high-resolution critical windows."""
from timeline import *

def critical(row):
    t=float(row[1])
    return int(row[2]) or min(abs(t-c) for c in (0.,.325,.40,.45,.475))<1e-10

def high(root,lane,subset=critical):
    track(root,lane)
    dest=root/'full'/lane
    dest.mkdir(exist_ok=True,parents=True)
    lib=kernel(root)
    for f,r in frames(root,lane):
        if not subset(r):continue
        output=dest/(f.stem+'.json')
        ref=json.loads((root/'clock'/lane/output.name).read_text())
        if output.exists():
            if json.loads(output.read_text())['field_sha']!=ref['field_sha']:
                raise ValueError('stale control')
            continue
        st=time.monotonic()
        t,N,a,x=field(f)
        g=Grid(a)
        d=observe(g,lib)
        if abs(d['Z']-ref['Z'])>1e-7:
            raise ValueError('quadrature')
        d.update(t=t,N=N,field_sha=ref['field_sha'],event=int(r[2]),tail=float(r[10]),zones=ref['zones'])
        save(output,d)
        print('full',lane,t,d['full'],d['rates']['projected']['logC'],round(time.monotonic()-st,2),flush=True)

if __name__=='__main__':
    root=Path(sys.argv[1]).resolve()
    for lane in sys.argv[2:]:
        while not (root/'flow'/lane/'trace').exists() or 'COMPLETE' not in (root/'flow'/lane/'trace').read_text():
            time.sleep(8)
        high(root,lane)

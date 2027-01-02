"""Remove trace exchange between the three non-tracefree material forces."""
from geometry import Grid,field,sha,save,Path,json,np
import sys

def split(path,jet):
    t,N,a,_=field(path)
    if t!=jet['t'] or N!=jet['N'] or sha(path.read_bytes())!=jet['field_sha']:
        raise ValueError('detached pressure')
    g=Grid(a,jet['pad'])
    # q tr(V) is quartic in the retained modes. Integrate with >4K nodes.
    q=np.zeros(g.sh)
    for j,b in enumerate(g.S):
        q+=(1 if j<3 else 2)*g.real(b)**2
    if abs(q.mean()/jet['Z']-1)>1.e-8:
        raise ValueError('strain quadrature')
    h2=float(np.mean(q*q))
    hw=sum(float(np.mean(q*g.real(b)**2))/2 for b in g.spin)
    # tr(cof S) = -q/2. For V_iso=(tr V)Id/3, delta I=delta Z=0.
    traces={'strain':-h2,'rotation':hw,'pressure':h2-hw}
    iso={k:np.sqrt(6)*v/(2*jet['I']) for k,v in traces.items()}
    dev={k:jet['rates'][k]['eta']-iso[k] for k in traces}
    return dict(t=t,field_sha=jet['field_sha'],pad=g.n,h2=h2,hw=hw,eta_iso=iso,eta_dev=dev)

def add(root,lane):
    dest=root/'pressure'/lane
    dest.mkdir(exist_ok=True,parents=True)
    for f in sorted((root/'full'/lane).glob('state*.json')):
        target=dest/f.name
        if not target.exists():
            row=split(root/'flow'/lane/(f.stem+'.bin'),json.loads(f.read_bytes()))
            save(target,row)
            print(lane,row['t'],row['eta_dev'],flush=True)

if __name__=='__main__':
    for lane in sys.argv[2:]:
        add(Path(sys.argv[1]),lane)

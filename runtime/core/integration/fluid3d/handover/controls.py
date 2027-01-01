"""Finite-volume checks and common-horizon challenges after the cheap screen."""
from evolve import WORST, Path, run, np, need, json, sha, sys, write, dns
from observe import read, save, nodes
from nemesis import scores, probe
from scipy.integrate import simpson
from contextlib import redirect_stdout
import io
import compact_packet


def packet(root,out,box):
    N=40*box
    ic=root/f'packet-{box}.npz'
    if not ic.exists():
        with redirect_stdout(io.StringIO()):
            compact_packet.build(WORST/'ic/opt09.npz',40,box,.55,1.5,ic)
    meta=json.loads(str(np.load(ic)['meta']))
    need(meta['parent']=='opt09.npz' and meta['box']==box and meta['baseN']==40,'wrong packet')
    folder=root/f'packet-{box}'
    rows=run(folder,ic,N,end=2,sample=.02,dt=.004,cfl=.8,threads=2,cloud=8)
    volume=meta['volume']
    data=[]
    for row in rows:
        data.append(dict(t=row['t'],E=volume*row['E'],Z=volume*row['Z'],tail=row['tail'],
                         integrals=volume*np.array(row['ledger']),marker=row['marker']))
    result=dict(source=sha(ic),meta=meta,rows=data,raw=rows,dx=2*np.pi*box/N,
                cutoff=((N-1)//3)/box,simulation=json.loads((folder/'run.json').read_text())['spec'])
    save(out/f'packet-{box}.json.gz',result)
    return result


def refine(root,out,name):
    ic=root/'challengers'/(name+'.npz')
    folder=root/(name+'-48')
    data=run(folder,ic,48,end=20,dt=.005,cfl=.55,threads=1,cloud=7)
    dst=out/(name+'-48.json.gz')
    if dst.exists():
        rec=read(dst)
        need(rec['input']==sha(ic) and rec['code']==sha(Path(__file__)),'changed refinement')
        return
    g=dns.Mesh((48,)*3,[1.]*3)
    records=[]
    for row in data:
        with np.load(folder/row['path']) as d:
            records.append(dict(**row,**probe(g,d['u'],1e-4,d['x'][0])))
    base=read(out/'nemesis'/(name+'.json.gz'))['rows']
    stop=min(scores(base)['steps'],scores(records)['steps'])+1
    save(dst,dict(input=sha(ic),code=sha(Path(__file__)),rows=records,
                  original=scores(base[:stop]),refined=scores(records[:stop]),extended=scores(records),
                  settings=json.loads((folder/'run.json').read_text())['spec']))


def supplements(root,out):
    for box in (1,2,3):
        packet(root,out,box)
    rank=read(out/'nemesis'/'rank.json.gz')
    leaders=rank['leaders']
    for name in sorted(set(leaders.values())):
        refine(root,out,name)


if __name__=='__main__':
    root=Path(sys.argv[1])
    supplements(root,root/'results')

from geometry import *
import sys

def frames(root,lane):
    folder=root/'flow'/lane
    if not (folder/'trace').exists() or 'COMPLETE' not in (folder/'trace').read_text():
        raise ValueError('unfinished '+lane)
    records=[v.split() for v in (folder/'trace').read_text().splitlines() if v.startswith('DYAD')]
    files=sorted(folder.glob('state*.bin'))
    if len(files)!=len(records) or records[-1][2]!='2':
        raise ValueError('bad timeline')
    return list(zip(files,records))

def measure(root,lane,subset=None,pad=None):
    dest=root/('full' if pad is None else 'pad'+str(pad))/lane
    dest.mkdir(parents=True,exist_ok=True)
    for f,r in frames(root,lane):
        if subset and not subset(r):continue
        output=dest/(f.stem+'.json')
        if output.exists():
            if json.loads(output.read_text())['field_sha']!=sha(f.read_bytes()):
                raise ValueError('different snapshot')
            continue
        d=evaluate(root,f,pad)
        if abs(d['t']-float(r[1]))>1e-12 or abs(d['Z']-float(r[4]))>1.e-7:
            raise ValueError('clock')
        d.update(event=int(r[2]),tail=float(r[10]))
        save(output,d)

if __name__=='__main__':
    root=Path(sys.argv[1]).resolve()
    for lane in sys.argv[2:]:
        measure(root,lane)

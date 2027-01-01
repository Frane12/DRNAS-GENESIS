"""A bounded additional spatial check when an opponent fails the paired grid test.

Run from the original field, never from an interpolated coarse endpoint. Keep
the original REFINE decision. The extra resolution has no matched dt/2 lane.
"""
from pathlib import Path
import shutil
import sys
import simultaneous_run as worker
import numpy as np
from fluid3d.simultaneous import check
from fluid3d.simultaneous.flow import need,Stage,step,markers0,norm
from fluid3d.simultaneous.experiments import DT,design,setup
from fluid3d.simultaneous.store import arrays,sha,digest,read,save


def segment(folder,g,spec,n):
    """Continue the fine path at exactly DT. Checkpoint every 25 intervals."""
    checkpoint = folder/'progress.json'
    if checkpoint.exists():
        state = read(checkpoint)
        path = folder/f"resume-{state['step']}.npz"
        need(sha(path)==state['sha256'],'changed spatial restart')
        with np.load(path,allow_pickle=False) as data:
            a,dye,x,J,work,cost = [data[k] for k in ('a','dye','x','J','work','cost')]
        markers = (dye,x,J)
        rows = read(folder/'rows.json.gz')
        rows = rows[:state['step']]
        need(len(rows)==state['step'] and digest(rows)==state['prefix'],'changed spatial prefix')
    else:
        _,a = setup(spec,g.shape)
        markers,work,cost,rows = markers0(g),np.zeros((8,7,3,3)),np.zeros(7),[]
    s = Stage(g,a,spec['nu'])
    for i in range(len(rows),n+1):
        m,x,J = markers
        summary = s.summary(i*DT,x,J,m)
        rows.append(dict(work=work,cost=cost,**summary))
        if i==n:
            break
        s,markers,inc,positive = step(s,markers,DT)
        work,cost = work+inc,cost+positive
        if (i+1)%25==0:
            path = folder/f'resume-{i+1}.npz'
            arrays(path,a=s.a,dye=markers[0],x=markers[1],J=markers[2],work=work,cost=cost)
            save(folder/'rows.json.gz',rows)
            save(checkpoint,dict(step=i+1,sha256=sha(path),prefix=digest(rows)))
            (folder/f'resume-{i+1-25}.npz').unlink(missing_ok=True)
    return {k:np.stack([r[k] for r in rows]) for k in rows[0]}


def extra(root,case,source,mode):
    spec = case['receipt']['spec']
    base,fine,n = design(spec)
    shape = (20,192,20) if spec['family']=='unmix' else (28,)*3
    key = digest(dict(spec=spec,source=source))
    origin = root/'cases'/key/'ledger.json.gz'
    need(sha(origin)==case['receipt']['ledger'],'original ledger changed')
    identity = dict(ledger=case['receipt']['ledger'],module=sha(Path(__file__)),shape=list(shape))
    folder = root/'refinements'/digest(identity)
    path = folder/'control.json.gz'
    g,_ = setup(spec,shape)
    if path.exists():
        need(read(folder/'receipt.json')==dict(identity=identity,sha256=sha(path)),'changed control')
        rows = {k:np.asarray(v) for k,v in read(path).items()}
    else:
        need(mode=='run','missing adaptive control')
        print('SPATIAL CHECK',shape,spec['family'],flush=True)
        rows = segment(folder/'partial',g,spec,n)
        save(path,rows)
        save(folder/'receipt.json',dict(identity=identity,sha256=sha(path)))
        shutil.rmtree(folder/'partial')
    audit = check.trajectory(rows,g,spec['nu'],DT)
    d = read(origin)
    controls = d['lanes']
    a,b = [np.asarray(controls[r]['storage']) for r in ('base','space')]
    scale = max(1.,norm(a))
    spread = np.max(abs(a-b),axis=(1,2,3,4))/scale
    flagged = np.flatnonzero(spread>.02)
    need(len(flagged) and len(rows['t'])==n+1,'unconfirmed spatial warning')
    # The existing time and space decisions stand. Isolate the critical time range.
    differences = np.max(abs(b-rows['storage']),axis=(1,2,3,4))/max(1.,norm(b))
    return dict(identity=identity,control=sha(path),first_warning=float(rows['t'][flagged[0]]),
                original_spread=float(spread.max()),additional_spread=float(differences.max()),
                peak_time=float(rows['t'][spread.argmax()]),audit=audit,original_status='REFINE',
                promotion=False)


def run(root,index,mode):
    record = read(root/f'round-{index:04}/result.json')
    source = digest(worker.binding())
    need(record['source']==source,'different solver')
    selected = {name:v for name,v in record['results'].items() if 'space/GRID_SPREAD' in v['flags']}
    if mode=='run':
        with worker.lock(root/'refinements'):
            checked = {k:extra(root,v,source,mode) for k,v in selected.items()}
    else:
        checked = {k:extra(root,v,source,mode) for k,v in selected.items()}
    return dict(result=digest(record),additional=checked,proof=False)


if __name__=='__main__':
    mode,location,index,path = sys.argv[1:]
    need(mode in ('run','audit'),'invalid spatial check')
    save(Path(path),run(Path(location),int(index),mode))

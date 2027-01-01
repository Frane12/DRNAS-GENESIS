"""Restartable segments of a single trajectory. Dense fields exist only in the scratch cache."""
from pathlib import Path
import numpy as np
from .experiments import DT,design,setup
from .flow import Stage,markers0,step,need,norm
from .store import sha,digest,read,save,arrays

CHUNK = 20


def plan(spec,role):
    base,fine,n = design(spec)
    stride = 2 if role=='time' else 1
    return (fine if role=='space' else base),DT/stride,n*stride


def block_path(folder,index):
    return folder/f'block-{index//CHUNK:04}.npz'


def node(folder,i):
    with np.load(block_path(folder,i),allow_pickle=False) as data:
        return tuple(data[k][i%CHUNK] for k in ('a','dye','x','J'))


def run(folder,spec,role,source):
    shape,h,last = plan(spec,role)
    meta = dict(source=source,spec=spec,shape=list(shape),role=role,h=h,last=last)
    index = folder/'progress.json'
    if index.exists():
        receipt = read(index)
        need(receipt['meta']==meta,'checkpoint design changed')
        blocks = receipt['blocks']
        for j,value in enumerate(blocks):
            need(sha(block_path(folder,j*CHUNK))==value,'checkpoint hash mismatch')
    else:
        blocks = []
    start = len(blocks)*CHUNK
    if start>last:
        return 'cached'
    g,a = setup(spec,shape)
    if start:
        with np.load(block_path(folder,start-1),allow_pickle=False) as data:
            a,dye,x,J,work,cost = [data['next_'+k] for k in ('a','dye','x','J','work','cost')]
        markers = (dye,x,J)
    else:
        markers = markers0(g)
        work = np.zeros((8,7,3,3))
        cost = np.zeros(7)
    s = Stage(g,a,spec['nu'])
    print('RESUME' if start else 'SOLVE',spec['family'],role,start,last,flush=True)
    for begin in range(start,last+1,CHUNK):
        nodes = []
        for i in range(begin,min(begin+CHUNK,last+1)):
            dye,x,J = markers
            row = s.summary(i*h,x,J,dye)
            nodes.append(dict(a=s.a,dye=dye,x=x,J=J,work=work,cost=cost,**row))
            if i<last:
                s,markers,inc,positive = step(s,markers,h)
                work = work+inc
                cost = cost+positive
        path = block_path(folder,begin)
        arrays(path,**{k:np.stack([r[k] for r in nodes]) for k in nodes[0]},
               next_a=s.a,next_dye=markers[0],next_x=markers[1],next_J=markers[2],
               next_work=work,next_cost=cost)
        blocks.append(sha(path))
        save(index,dict(meta=meta,blocks=blocks))
    return 'resumed' if start else 'new'


def collect(folder):
    receipt = read(folder/'progress.json')
    meta = receipt['meta']
    blocks = []
    for i,expected in enumerate(receipt['blocks']):
        path = block_path(folder,i*CHUNK)
        need(sha(path)==expected,'changed checkpoint')
        with np.load(path,allow_pickle=False) as data:
            blocks.append({k:data[k] for k in data.files
                           if not k.startswith('next_') and k not in ('a','dye','x','J')})
    out = {k:np.concatenate([b[k] for b in blocks]) for k in blocks[0]}
    need(len(out['t'])==meta['last']+1,'incomplete trajectory')
    return out


def refine(folder,spec,indices):
    """Local step-doubling error on the dt/2 history, confined to flagged intervals."""
    shape,h,last = plan(spec,'time')
    g,_ = setup(spec,shape)
    windows = []
    for i in sorted(set(min(last-2,max(0,2*j-1)) for j in indices)):
        a,*markers = node(folder,i)
        s = Stage(g,a,spec['nu'])
        times,values = [],[]
        for j in range(5):
            times.append(h*(i+j/2))
            values.append(np.trace(s.masses[1],axis1=-2,axis2=-1))
            if j<4:
                s,markers,_,_ = step(s,markers,h/2)
        ref = node(folder,i+2)[0]
        windows.append(dict(times=times,Z=values,field_error=norm(ref-s.a)))
    return windows

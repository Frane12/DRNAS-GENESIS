"""Chronological, distinct-node search with a separately priced moving boundary."""
from physics import *
from axes import envelope,rotation_gate,oblique
from miller import cache
from evolve import write
from trials import panel
from scipy.linalg import eigvalsh

ZONES=['C','N','O']
GROUPS={'K5':['K5-80','K5-80-half','K5-112','K5-144'],
        **{f'phase{i}':[f'phase{i}-{suffix}' for suffix in ('base','time','space')] for i in (0,4,9)}}
TAIL=.01


def describe(raw):
    G,B,H=[np.array(raw[k]) for k in ('G','B','H')]
    drivers=np.asarray(raw['forces'])
    axes=[envelope(G[i],B[i],H[i],drivers[:,:,i]) for i in range(3)]
    for i,a in enumerate(axes):
        a['oblique']=oblique(G[i],B[i])
        if a['rank']==3:
            a['capacity']=max(0.,eigvalsh(a['J'],G[i])[-1])
    band=raw['band']
    return dict(t=raw['t'],axes=axes,rate=np.trace(B,axis1=1,axis2=2),
                spectral={k:float(np.trace(band[k])) for k in
                          ('G','self','mixed','outside_pair','viscous','rate','boundary')},
                edge=band['edge'],tail=band['tail'],cut=band['upper_cut'])


def chain(data):
    # All conditions use signed data available by the node; no future max.
    times=[d['t'] for d in data]
    p=np.asarray([r['rate'] for r in data])
    r=np.asarray([[a.get('relative',np.nan) if a.get('rank',3)==3 else np.nan for a in d['axes']] for d in data])
    records=[]
    highest=-np.inf
    for j,d in enumerate(data):
        b=d['spectral']
        if j and min(b['G'],b['G']-b['boundary'])>highest and b['rate']>0:
            records.append(j)
        highest=max(highest,b['G'])
    found=[]
    for a in range(3):
        for off in range(1,len(data)):
            if not (r[off-1,a]>0>=r[off,a]):
                continue
            on=next((k for k in range(off+1,len(data)) if r[k,a]>0),None)
            if on is None:
                continue
            stop=next((k for k in range(on+1,len(data)) if r[k,a]<=0),len(data))
            for b in range(3):
                if a==b:
                    continue
                hand=next((k for k in range(on+1,stop) if p[k-1,b]<=0 and
                           p[k,b]>max(p[k,a],0) and p[k].sum()>0),None)
                rec=next((k for k in records if hand is not None and k>hand and
                          p[k,b]>max(p[k,a],0)),None)
                loc=[off,on,hand,rec]
                extra={}
                if 'capacity' in data[off]['axes'][a] and all(
                        'capacity' in row['axes'][a] for row in data[off:on+1]):
                    window=[row['axes'][a] for row in data[off:on+1]]
                    def integral(vals):
                        return float(.5*np.diff(times[off:on+1])@(np.array(vals[1:])+vals[:-1]))
                    extra=dict(demand=-r[off,a],rise=r[on,a]-r[off,a],
                               capacity=integral([u['capacity'] for u in window]),
                               slope=integral([u['slope_block'][-1] for u in window]))
                if hand is not None:
                    extra.update(leader=ZONES[int(p[hand].argmax())],
                                 share=p[hand,b]/p[hand].sum())
                found.append(dict(source=ZONES[a],receiver=ZONES[b],indices=loc,**extra,
                                  times=[times[k] if k is not None else None for k in loc]))
    return found,records


def assess(series):
    results={}
    for group,names in GROUPS.items():
        lanes={}
        for name in names:
            d=series[name]
            events,records=chain(d)
            flagged=[v['t'] for v in d if max(v['tail'],v['tailD'])>TAIL or not v['resolved'] or v['cut'] or v['edge']>TAIL
                     or any(a['status']!='PASS' for a in v['axes'])]
            lanes[name]=dict(events=events,records=records,first_warning=min(flagged,default=None))
        # A family-level witness requires the same source, receiver, time brackets,
        # robust signs and an already clean prefix on every control.
        candidates=[]
        for event in lanes[names[0]]['events']:
            if None in event['times']:
                continue
            a,b=event['source'],event['receiver']
            links=[]
            for n in names:
                choices=[x for x in lanes[n]['events'] if x['source']==a and x['receiver']==b
                         and None not in x['times']]
                if not choices:
                    break
                links.append(min(choices,key=lambda x:norm(np.subtract(x['times'],event['times']))))
            if len(links)!=len(names):
                continue
            spread=np.ptp([x['times'] for x in links],axis=0)
            clean=all(lanes[n]['first_warning'] is None or lanes[n]['first_warning']>x['times'][-1]
                      for n,x in zip(names,links))
            margins=[]
            for n,x in zip(names,links):
                d=series[n]
                i,j,k,l=x['indices']
                a0,b0=ZONES.index(a),ZONES.index(b)
                peak=max(t['spectral']['G'] for t in d[:l])
                v=d[l]['spectral']
                margins.append([-d[i]['axes'][a0]['relative'],d[j]['axes'][a0]['relative'],
                                d[k]['rate'][b0],d[k]['rate'][b0]-d[k]['rate'][a0],
                                min(v['G'],v['G']-v['boundary'])-peak])
            margin=np.min(margins,axis=0)-np.ptp(margins,axis=0)
            step=max(d['t'] for d in [series[n][1] for n in names])
            candidates.append(dict(source=a,receiver=b,spread=spread,margin=margin,clean=clean,
                status='PASS' if clean and np.all(margin>0) and max(spread)<=step+1e-14 else 'REFINE'))
        any_path=any(None not in x['times'] for lane in lanes.values() for x in lane['events'])
        warning=any(lane['first_warning'] is not None for lane in lanes.values())
        verdict='PASS' if any(c['status']=='PASS' for c in candidates) else (
                'REFINE' if warning or any_path else 'OPEN')
        results[group]=dict(status=verdict,lanes=lanes,candidates=candidates)
    return results


def align_half(folder,rows):
    # Reprice each jump using the previous COMMON mask on the current state.
    # Adding two boundary terms would use two different velocity fields.
    g=Mesh((80,)*3,[1.]*3)
    aligned=[]
    jumps=[]
    last=None
    for i in range(0,len(rows),2):
        v=rows[i]['view']
        q=rows[i]['raw']['band']['center2']
        with np.load(folder/f'{i:03}.npz') as data:
            w=g.curl(data['u'][:3])
        def mass(a):
            k=(g.q>=a/4)&(g.q<4*a)
            return np.trace(moment(g,w*k,w))/2
        jump=0. if last is None else mass(q)-mass(last)
        aligned.append(dict(v,spectral=dict(v['spectral'],boundary=jump)))
        jumps.append(jump)
        last=q
    return dict(boundaries=jumps,events=chain(aligned)[0],records=chain(aligned)[1])


def split(folder,dest,book):
    from observe import observe
    opt=book['spec']
    dest.mkdir(exist_ok=True,parents=True)
    g=Mesh((opt['N'],)*3,opt['lens'])
    x0=np.load(folder/'000.npz')['x']
    names=('radial','turn','stretch','visc','projection','mask','quadrature')
    channels=[]
    for i,r in enumerate(book['rows']):
        out=dest/f'{i:03}.json.gz'
        if out.exists():
            d=read(out)
        else:
            prior=WORST.parents[2]/'ns_research/replays/0.43.0'/folder.name/'nodes'/out.name
            old=read(prior) if prior.exists() else None
            if old and old['solve']['sha256']==r['sha256'] and old['observer']==sha(HERE.parent/'handover/observe.py'):
                q=old['zone']
            else:
                with np.load(folder/r['path']) as f:
                    q=observe(g,f['u'],f['x'],x0,opt['nu'])['zone']
            d=dict(snapshot=r['sha256'],observer=sha(HERE.parent/'handover/observe.py'),
                   matrices={k:q[k] for k in names})
            save(out,d)
        need(d['snapshot']==r['sha256'] and d['observer']==sha(HERE.parent/'handover/observe.py'),
             'different material split')
        channels.append({k:np.asarray(t) for k,t in d['matrices'].items()})
    return channels


def sources():
    files=list(HERE.glob('*.py'))+[HERE.parent/'handover'/f for f in (
        'evolve.py','pressure.py','observe.py','particles.py','advance.cpp','memory.py',
        'record.cpp','nemesis.py','balances.py')]
    files.extend([HERE.parent/'simultaneous'/'flow.py',WORST/'worst3d.py',WORST/'ic/opt09.npz'])
    return {str(f.relative_to(HERE.parents[4])):sha(f) for f in files}


def build(work,source):
    import memory
    work.mkdir(parents=True,exist_ok=True)
    out=work/'ledger'
    out.mkdir(exist_ok=True)
    panel(work)
    for name in GROUPS['K5']:
        folder=source/name
        if not (folder/'run.json').exists():
            folder=work/name/'fields'
            if name.startswith('K5-80'):
                memory.run(folder,80,half=name.endswith('half'))
            else:
                run(folder,WORST/'ic/opt09.npz',int(name[3:]),cfl=1.1 if name=='K5-144' else .55,threads=4)
        expected=41 if name.endswith('half') else 21
        book=json.loads((folder/'run.json').read_text())
        if len(book['rows'])<expected:
            if name.startswith('K5-80'):
                memory.run(folder,80,half=name.endswith('half'))
            else:
                run(folder,WORST/'ic/opt09.npz',int(name[3:]),cfl=1.1 if name=='K5-144' else .55,threads=4)
        measure(folder,work/name/'nodes',expected)
    series={}
    for names in GROUPS.values():
        for name in names:
            folder=work/name/'fields'
            if not (folder/'run.json').exists():
                folder=source/name
            book=json.loads((folder/'run.json').read_text())
            need(len(book['rows'])==(41 if name.endswith('half') else 21),'incomplete physical clock')
            metrics=cache(folder,work/name,book)
            terms=split(folder,work/name/'channels',book)
            rows=[]
            for i,r in enumerate(book['rows']):
                x=read(work/name/'nodes'/f'{i:03}.json.gz')
                need(x['snapshot']==r['sha256'],'missing control')
                view=describe(x)
                view['rotation_gate']=rotation_gate(np.array(x['G']),np.array(x['B']),view['axes'],terms[i])
                view['tailD']=metrics[i]['tailD']
                view['resolved']=x['knot_distance']>0 and all(metrics[i][k]['status']=='PASS' for k in ('moving','all'))
                rows.append(dict(miller=metrics[i],raw=x,view=view,channels=terms[i]))
            if name=='K5-80-half':
                alignment=align_half(folder,rows)
            series[name]=[x['view'] for x in rows]
            save(out/(name+'.json.gz'),dict(book=book,rows=rows))
    from observe import literal
    write(out/'registry.json',json.loads(json.dumps(dict(schema='JOJO_MILLER_1',axes=ZONES,
          forces=FORCES,groups=assess(series),aligned=alignment,tail_limit=TAIL,proof=False,regularity='OPEN',
          sources=sources(),files={p.name:sha(p) for p in sorted(out.glob('*.json.gz'))}),
          default=literal,allow_nan=False)))


if __name__=='__main__':
    import fcntl
    work=Path(sys.argv[1])
    work.mkdir(parents=True,exist_ok=True)
    with (work/'.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        build(work,Path(sys.argv[2]))

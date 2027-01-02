"""Generate equal shell-energy fields and rank them by sustained joint concentration."""
from timeline import *
from scipy.integrate import trapezoid

def mutate(root,amplitude,seed):
    data=np.fromfile(root/'flow/ic.bin',float).reshape(-1,9)
    rng=np.random.default_rng(seed)
    noise=fft.rfftn(rng.standard_normal((24,24,24)))
    k=data[:,:3].astype(int).T
    phase=np.exp(1j*amplitude*np.angle(noise[tuple(k)]))
    a=data[:,3:6]+1j*data[:,6:]
    b=a*phase[:,None]
    if np.max(abs(abs(a)-abs(b)))>1e-14:
        raise ValueError('mode energy')
    data[:,3:6]=b.real
    data[:,6:]=b.imag
    return data

def challenge(root):
    root=root.resolve()
    out=root/'nemesis'
    out.mkdir(exist_ok=True)
    label=(root/'flow/labels.bin').read_bytes()
    panel=[]
    for i,angle in enumerate([0.,.04,.12,.27,.54,.91,1.45]):
        folder=out/f'phase{i}'
        folder.mkdir(exist_ok=True)
        seed=45300+i
        ic=mutate(root,angle,seed).tobytes()
        for filename,data in [('ic.bin',ic),('labels.bin',label)]:
            p=folder/filename
            if p.exists() and p.read_bytes()!=data:
                raise ValueError('seed mismatch')
            p.write_bytes(data)
        log=folder/'trace'
        if not log.exists() or 'COMPLETE' not in log.read_text():
            with log.open('w') as stream:
                subprocess.run([root/'flow/native','32','.005','.30',str(NU),'1','state'],
                               cwd=folder,stdout=stream,stderr=subprocess.STDOUT,check=True)
        rows=[]
        for p in sorted(folder.glob('state*.bin')):
            d=light(root,p)
            rows.append({k:d[k] for k in ('t','E','Z','C','F','chi','eta','field_sha')})
        if abs(rows[-1]['t']-.30)>1e-10 or abs(rows[0]['E']-.5)>1e-10 or abs(rows[0]['Z']-4.89255963064659)>1e-9:
            raise ValueError('unmatched times or invariants')
        ref=panel[0]['rows'][0] if panel else rows[0]
        # Score on fixed clock only, no extra weight for hitting a record.
        q=[r for r in rows if abs(40*r['t']-round(40*r['t']))<1e-9]
        v=[max(0.,min(r[k]/ref[k] for k in ('C','chi','eta'))) for r in q]
        score=trapezoid(v,[r['t'] for r in q])/.30
        print(i,score,flush=True)
        panel.append(dict(id=i,amplitude=angle,seed=seed,score=score,rows=rows,
                          tail=max(float(s.split()[10]) for s in log.read_text().splitlines() if s.startswith('DYAD'))))
    save(root/'nemesis.json',dict(status='REFINE',scope='finite matched phase search',panel=panel,
                                 winner=max(panel,key=lambda a:a['score'])['id']))

if __name__=='__main__':
    challenge(Path(sys.argv[1]))

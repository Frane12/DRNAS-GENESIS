"""Integrity, common intervals and quantitative effects of the changed reference and strain cap."""
import csv,zipfile
from lap44 import *
from collections import defaultdict
cases=('base','swap','early','late','deep')
def norm(o):return json.loads(json.dumps(o,default=str))
def sha(b):return hashlib.sha256(b).hexdigest()
def get(key,folder):
    base=key=='base'
    dr=HERE41 if base else ROOT43
    file='r24-self.json.out' if base else key+'.json.out'
    meta=next(r for r in json.loads((dr/'archives.json').read_text()) if
              (r.get('file')==file if base else r['label']==key))
    raw=(dr/file).read_bytes()
    assert sha(raw)==meta['json_sha256' if base else 'sha256']
    if folder:
        archive=folder/('ci42' if base else 'ci43')/(meta['name']+'.zip')
        assert sha(archive.read_bytes())==meta['archive_sha256' if base else 'zip_sha256']
        with zipfile.ZipFile(archive) as z:
            assert z.testzip() is None and z.namelist()==[file] and z.read(file)==raw
    d=json.loads(raw)
    at,s=modes(key)
    assert d['case']==norm(case) and F(d['h'])==h==F(25,576)
    assert d['support']==norm(sorted(s)) and d.get('switch',0)==at
    assert d['constants']==norm(C)
    path=d['paths']['phase']
    new=norm(sharper(d,42,'phase'))
    assert base or (new==d['slope'] and new['negative_cells']==meta['negative'] and
                    new['time']==meta['time'] and path['through']==meta['through'] and
                    path['failed']==meta['failed'] and path['trace'][383]['b']==meta['b24'])
    return d,new

def trace(path,local):
    a=b=F();neg=0
    tt=path['trace']
    for i,t in enumerate(tt):
        assert max(a,F(t['a']))==F(t['A']) and max(b,F(t['b']))==F(t['B'])<F(t['R'])
        a,b=F(t['a']),F(t['b'])
        assert min(a,b)>=0
        if t['method']=='tangent':assert 3*C[t['tau']]*F(t['R'])<=4*nu*F(t['y'])
        if neg==i and F(t['hi'])<0:neg+=1
    assert path['negative']==neg and F(path['negative_time'])==neg*h/16
    if local:
        assert path['count']==len(tt) and F(path['through'])==len(tt)*h/16
        assert path['b24']==tt[383]['b'] and path['b36']==tt[575]['b']
    else:
        assert path['failed']==[len(tt)//16+1,len(tt)%16+1]
        assert F(path['through'])==F(len(tt),16) and F(path['time'])==len(tt)*h/16
    return tt

def validate(folder=None):
    results={};boxes=defaultdict(list);counts=[0,0]
    for key in cases:
        d,new=get(key,folder)
        path=d['paths']['phase'];t=trace(path,False);counts[0]+=len(t)
        if key=='base':ref=d;old=t
        if key in ('late','deep'):
            assert t[:320]==old[:320] and d['cells'][:20]==ref['cells'][:20] and d['rates'][:20]==ref['rates'][:20]
        phys=path['physical'];rows=phys['rows']
        assert len(rows)==len(t)//16
        joint=0
        for i,u in enumerate(rows,1):
            assert u['step']==i and F(u['time'])==i*h
            for k in ('E','Z','rho','P_integral'):
                lo,hi=map(F,u[k]);assert lo<=hi
                boxes[i,k].append((lo,hi))
            joint+=int(F(u['P_integral'][0])>0 and F(u['Z'][1])<F(phys['Z0']) and F(u['rho'][1])<F(phys['rho0']))
        b={j:t[j*16-1]['b'] for j in (20,24,28,32,36)}
        change={j:float(1-F(x)/F(old[16*j-1]['b'])) for j,x in b.items()}
        r={}
        for k in ('r0','r1'):
            v=[F(x[k]) for x in d['cells'][20:24]]
            w=[F(x[k]) for x in ref['cells'][20:24]]
            r[k]=dict(bounds=v,reductions=[float(1-i/j) for i,j in zip(v,w)],sum_reduction=float(1-sum(v)/sum(w)))
        raw=(ROOT43/(key+'-lap.json.out')).read_bytes()
        o=json.loads(raw);assert o['key']==key
        ts=trace(o,True);counts[1]+=len(ts)
        assert len(o['cells'])==len(ts)//16+1
        for j,c in enumerate(o['cells']):
            assert c['j']==j+1 and F(c['new'])==min(F(c['old']),F(c['grid']['rate']))
            if j<len(d['cells']):assert c['old']==d['cells'][j]['m'] and c['source']=='archive'
            else:assert c['source']=='extra'
        if key=='base':oldlap=ts
        if key in ('late','deep'):assert ts[:320]==oldlap[:320]
        n=o['negative']
        assert n<len(ts) and F(ts[n]['hi'])>=0
        lapdata=dict(sha256=sha(raw),negative=n/16,negative_time=o['negative_time'],through=len(ts)/16,time=o['through'],
                     b24=o['b24'],b36=o['b36'],last_hi=ts[n-1]['hi'],next_hi=ts[n]['hi'],
                     improved=sum(F(x['new'])<F(x['old']) for x in o['cells']),
                     old_m21=o['cells'][20]['old'],new_m21=o['cells'][20]['new'],
                     extra_cells=[x['j'] for x in o['cells'] if x['source']=='extra'])
        assert new['negative_parts']<len(t) and F(new['worst']['hi'])<0<=F(new['first']['hi'])
        results[key]=dict(modes=len(d['support']),switch=d.get('switch',0)+1,negative=new['negative_parts']/16,
            negative_time=new['time'],through=len(t)/16,time=path['time'],failed=path['failed'],
            worst_hi=new['worst']['hi'],first_unresolved=new['first'],physical_end=rows[-1],joint=joint,
            b=b,b_reduction=change,block=r,lap44=lapdata)
        print(key,'strict',new['negative_parts']/16,n/16,'joint',joint,'last',float(F(ts[n-1]['hi'])),'next',float(F(ts[n]['hi'])))
    ranges={};multi=0
    for (i,k),bounds in sorted(boxes.items()):
        lo=max(x for x,y in bounds);hi=min(y for x,y in bounds)
        assert lo<=hi
        multi+=int(len(bounds)>1)
        ranges.setdefault(i,{})[k]=[lo,hi]
    dns={}
    for grid in (80,96):
        file=ROOT43.parent/'RAW-H12-DISSIPATION40'/f'dns-{grid}-256.csv'
        with file.open() as f:rows=list(csv.DictReader(f))
        assert len(rows)==257
        missed=[]
        for i,box in ranges.items():
            assert abs(F(rows[2*i]['t'])-i*h)<F(1,10**12)
            for k in ('E','Z','rho'):
                lo,hi=box[k]
                if not lo<=F(rows[2*i][k])<=hi:missed.append((i,k))
        dns[grid]=dict(tests=len(ranges)*3,outside=missed)
    print(counts,multi,dns)
    out=dict(accepted_parts={'phase':counts[0],'lap44':counts[1]},common_intervals=multi,DNS=dns,
             results=results,intersections=ranges)
    (ROOT43/'results.json').write_text(json.dumps(out,default=str,indent=2,sort_keys=True)+'\n')

if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    validate(Path(sys.argv[1]) if len(sys.argv)>1 else None)

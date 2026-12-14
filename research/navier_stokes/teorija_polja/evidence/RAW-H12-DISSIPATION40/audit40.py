"""Audit integrity and carried endpoints of WINDOW39 and DISSIPATION40, plus grid diagnostics."""
from pathlib import Path
import csv,hashlib,zipfile,sys,json,math
from fractions import Fraction as F
from collections import defaultdict
HERE=Path(__file__).resolve().parent
h=F(25,576)
fields=('E','Z','rho','P_integral')

def summarize(data):
    traces=0;boxes=defaultdict(list);summary={}
    for (run,label),v in sorted(data.items()):
        assert F(v['h'])==h and v['case']['seed']==417150 and F(v['case']['nu'])==F(1,200)
        s=set(map(tuple,v['support']))
        assert all(tuple(-y for y in k) in s for k in s)
        assert len(s)==int(''.join(i for i in label if i.isdigit()))
        if run=='40' and ('39',label) in data:
            prev=data['39',label]
            assert prev['support']==v['support']
            for name in ('1','16'):
                t=v['paths']['old'+name]
                assert all(t[k]==x for k,x in prev['paths'][name].items())
        entries={}
        for name,path in v['paths'].items():
            n=path['n'] if 'n' in path else int(name)
            a=b=F(0);count=0;neg=0
            for z in path['trace']:
                assert max(b,F(z['b']))==F(z['B'])<F(z['R'])
                assert max(a,F(z['a']))==F(z['A'])
                if z['method']=='tangent':
                    L,y=map(F,z['tangent'])
                    assert y>0 and L>=1 and 3*F(6,7)*F(z['R'])<=4*F(1,200)*y
                a=F(z['a']);b=F(z['b'])
                if count==neg and F(z['hi'])<0:neg+=1
                count+=1
            traces+=count
            assert neg==path['negative'] and F(path['through'])==F(count,n)
            assert h*count/n==F(path['time']) and h*neg/n==F(path['negative_time'])
            assert path['failed']==[1+count//n,1+count%n] and count//n<len(v['cells'])
            phys=path['physical'];rows=phys['rows']
            assert len(rows)==count//n
            joint=0
            for i,r in enumerate(rows,1):
                assert i==r['step'] and h*i==F(r['time'])
                for field in fields:
                    lo,hi=map(F,r[field]);assert lo<=hi
                    boxes[i,field].append((lo,hi))
                if F(r['P_integral'][0])>0 and F(r['Z'][1])<F(phys['Z0']) and F(r['rho'][1])<F(phys['rho0']):joint+=1
            entries[name]=dict(error_cells=count/n,negative_cells=neg/n,error_time=path['time'],negative_time=path['negative_time'],
                b12=path['b12'],failed=path['failed'],first_unknown_slope=path['trace'][neg]['hi'] if neg<count else None,
                end=rows[-1],joint_count=joint,whole_cells=len(rows),dual_steps=sum(z.get('lam') is not None for z in path['trace']),
                tangent_steps=sum(z['method']=='tangent' for z in path['trace']))
        summary[run+'-'+label]=entries
    intersections={}
    for (i,key),vals in sorted(boxes.items()):
        lo=max(x for x,y in vals);hi=min(y for x,y in vals)
        assert lo<=hi
        intersections.setdefault(i,{})[key]=[str(lo),str(hi)]
    return dict(steps_across_all_paths=traces,common_intervals=sum(len(x)>1 for x in boxes.values()),
                results=summary,intersections=intersections)

def dns(intersections):
    def read(n,steps):
        with open(HERE/f'dns-{n}-{steps}.csv') as stream:
            rows=[{k:float(v) for k,v in x.items()} for x in csv.DictReader(stream)]
        assert len(rows)==steps+1
        for i,r in enumerate(rows):
            assert all(math.isfinite(x) for x in r.values())
            assert r['step']==i and abs(r['t']-50*i/(9*steps))<1e-14
            assert abs(r['P']-r['nuJ']-r['Zdot'])<1e-12
            assert abs(r['Edot_error'])<1e-12 and r['divergence']<1e-12
            assert abs(r['Z']/r['E']-r['rho'])<1e-12
        return rows
    samples={};grids={}
    for n,steps in [(48,128),(64,128),(64,256),(80,256),(96,256)]:
        rows=read(n,steps);samples[n,steps]=rows
        def extreme(k):
            vals=[x[k] for x in rows]
            return [min(vals),max(vals)]
        def integral(k):
            return sum(x[k]*(1 if i in (0,steps) else 4 if i%2 else 2) for i,x in enumerate(rows))*50/(27*steps)
        missed=[]
        for i,d in intersections.items():
            r=rows[i*steps//128]
            for k in ('E','Z','rho'):
                lo,hi=(float(F(v)) for v in d[k])
                if not lo<=r[k]<=hi:missed.append([i,k])
        p=integral('P');loss=integral('nuJ')
        grids[str(n)+'-'+str(steps)]=dict(end=rows[-1],initial=rows[0],bounds={k:extreme(k) for k in rows[0] if k!='step'},
            P_integral=p,nuJ_integral=loss,net_quadrature_defect=rows[-1]['Z']-rows[0]['Z']-p+loss,
            peak_ratio=max(x['P']/x['nuJ'] for x in rows),peak_P=max(rows,key=lambda x:x['P']),
            outside_intersections=missed)
    diffs=[]
    for a,b in [((48,128),(64,128)),((64,128),(64,256)),((64,256),(80,256)),((80,256),(96,256))]:
        pairs=list(zip(samples[a],samples[b][::b[1]//a[1]]))
        diffs.append(dict(pair=[a,b],max_abs={k:max(abs(x[k]-y[k]) for x,y in pairs) for k in ('E','Z','P','nuJ','rho','Zdot','rhodot')},
                end_Z_percent=100*abs(pairs[-1][0]['Z']/pairs[-1][1]['Z']-1)))
    return dict(grids=grids,differences=diffs)

def run(folder):
    data={}
    for rec in json.loads((HERE/'archives.json').read_text()):
        key=rec['key'];run=rec['campaign']
        alt=(HERE if run=='40' else HERE.parent/'RAW-H12-WINDOW39')/(key+'.json')
        if folder is None:
            raw=alt.read_bytes()
        else:
            path=folder/('ci'+run)/(rec['name']+'.zip')
            assert hashlib.sha256(path.read_bytes()).hexdigest()==rec['archive_sha256']
            with zipfile.ZipFile(path) as a:
                assert a.testzip() is None and a.namelist()==[key+'.json']
                raw=a.read(key+'.json')
            if alt.exists():assert alt.read_bytes()==raw
        assert hashlib.sha256(raw).hexdigest()==rec['json_sha256']
        data[run,key]=json.loads(raw)
    assert len(data)==8
    results=summarize(data)
    results['numerical']=dns(results['intersections'])
    (HERE/'results.json').write_text(json.dumps(results,indent=2,sort_keys=True)+'\n')
    print('Compared',len(data),'traces,',results['steps_across_all_paths'],'accepted steps,',results['common_intervals'],'common intervals')

if __name__=='__main__':
    if not __debug__:raise SystemExit('assertions required')
    run(Path(sys.argv[1]) if len(sys.argv)>1 else None)

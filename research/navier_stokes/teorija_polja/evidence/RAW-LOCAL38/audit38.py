"""Integrity, initial conditions, strict signs and intersections of LOCAL38 artifact traces."""
import json,sys,hashlib,zipfile
from pathlib import Path
from fractions import Fraction as F
HERE=Path(__file__).resolve().parent

def run(folder):
    results={}
    for x in json.loads((HERE/'results.json').read_text()):
        k=x['key']
        path=next(folder/(name+'.zip') for name in (k,x['name'],'github-actions-artifact-'+str(x['artifact'])) if (folder/(name+'.zip')).exists())
        assert 'sha256:'+hashlib.sha256(path.read_bytes()).hexdigest()==x['zip_digest']
        with zipfile.ZipFile(path) as a:
            assert a.testzip() is None and a.namelist()==[k+'.json']
            raw=a.read(k+'.json')
            assert hashlib.sha256(raw).hexdigest()==x['info']['sha256']
        comp=HERE/(k+'.json')
        if comp.exists():assert comp.read_bytes()==raw
        o=json.loads(raw);results[k]=o
        s=o['summary']
        assert all(v==s[p] for p,v in x['info'].items() if p!='sha256')
        if k.startswith('curve'):
            assert all(F(z['Zddot'][1])<0 and F(z['Pdot'][1])<0 and F(z['dissdot'][0])>0 for z in o['trace'])
            for label in ('H2','H3'):
                old=F(0)
                for z in o['trace']:
                    r=z[label]
                    assert F(r['incoming'])==old
                    old=F(r['end'])
                    assert old<=F(r['peak'])<F(r['cap'])
            continue
        rows=[p for r in o['rows'] for p in r['steps']]
        assert len(rows)==s['slices']*s['count']
        assert max(F(z['hi']) for z in rows)==F(s['worst_upper'])
        for name,ids in [('increasing',[i for i,z in enumerate(rows) if z['lo'] is not None and F(z['lo'])>0]),
                         ('decreasing',[i for i,z in enumerate(rows) if F(z['hi'])<0]),
                         ('unknown',[i for i,z in enumerate(rows) if F(z['hi'])>=0 and (z['lo'] is None or F(z['lo'])<=0)])]:
            assert ids==[i for a,b in s[name] for i in range(a,b)]
        if k.startswith('Turn'):
            assert F(rows[0]['lo'])<=F(1573,16000)<=F(rows[0]['hi'])
            assert all(F(z['prod'][0])>0 and F(z['diss'][0])>0 for z in rows)
    checks=0
    for series in (['H05-128','H05-192'],['H12-240','H12-320'],
                   ['Turn-128-30','Turn-192-30','Turn-192-60','Turn-320-60']):
        data=[[p for r in results[k]['rows'] for p in r['steps']] for k in series]
        n=max(map(len,data));last=min(map(len,data)) if series[0][0]=='H' else n
        for j in range(last):
            parts=[d[j if series[0][0]=='H' else j*len(d)//n] for d in data]
            lower=[F(v['lo']) for v in parts if v['lo'] is not None]
            if lower:
                assert max(lower)<=min(F(v['hi']) for v in parts)
                checks+=1
    print('Archives verified',len(results),'nonempty bounded intersections',checks)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions required')
    run(Path(sys.argv[1]))

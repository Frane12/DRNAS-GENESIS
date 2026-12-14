"""Verify the Actions ZIP files named by key or the GitHub artifact name, then replay scalar audits."""
from adapt import audit,HERE,json,sys,F
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

def read_all(path):
    results={}
    ci=json.loads((HERE/'ci.json').read_text())
    for row in ci['results']:
        key=row['key']
        p=next(path/(name+'.zip') for name in (key,'adapt36-'+key,'github-actions-artifact-'+str(row['artifact_id']))
               if (path/(name+'.zip')).exists())
        assert 'sha256:'+sha256(p.read_bytes()).hexdigest()==row['zip_digest']
        with ZipFile(p) as z:
            assert z.namelist()==[key+'.json'] and z.testzip() is None
            raw=z.read(key+'.json')
        assert sha256(raw).hexdigest()==row['sha256']
        o=json.loads(raw)
        assert o['case']['id']+'-'+str(o['modes'])==key
        assert len(o['cells'])==row['count'] and F(o['limit'])==F(29,250)
        assert {k:v['completed'] for k,v in o['routes'].items()}==row['completed']
        assert {k:v for k,v in o['routes']['combined'].items() if k!='trace'}==row['combined']
        audit(o)
        results[key]=o
        print('checked',key,flush=True)
    return results

if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions required')
    rows=read_all(Path(sys.argv[1]))
    print('Traces checked:',sum(r['completed'] for o in rows.values() for r in o['routes'].values()))

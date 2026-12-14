"""Reassemble jobs from a common initial field. Hashes are checked at every join."""
from prop45 import *
import zipfile
def sha(x):return hashlib.sha256(x).hexdigest()
def norm(obj):return json.loads(json.dumps(obj,default=str))
def inputs45(folder=None):
    data={'early':[],'late':[]}
    metadata=json.loads((ROOT45/'archives.json').read_text())
    assert len(metadata)==len(parts)==5
    for m in sorted(metadata,key=lambda a:a['label']):
        name=m['label'];file=name+'.json.out';key,lo,hi=parts[name]
        buf=(ROOT45/file).read_bytes()
        assert sha(buf)==m['sha256']
        if folder:
            arc=folder/'ci45'/(m['name']+'.zip')
            assert sha(arc.read_bytes())==m['zip_sha256']
            with zipfile.ZipFile(arc) as z:
                assert z.namelist()==[file] and z.testzip() is None and z.read(file)==buf
        x=json.loads(buf)
        assert x['case']==norm(case) and x['support']==norm(sorted(modes('deep')[1])) and F(x['h'])==h
        assert x['key']==key and [v['j'] for v in x['rows']]==list(range(lo,hi+1)) and m['cells']==hi-lo+1
        data[key].extend(x['rows'])
    assert data['early'][0]['start']==digest(field)
    for rows in data.values():
        assert all(w['end']==v['start'] and v['j']==w['j']+1 for w,v in zip(rows,rows[1:]))
    arc=next(m for m in json.loads((ROOT43/'archives.json').read_text()) if m['key']=='deep')
    assert sha((ROOT43/'deep.json.out').read_bytes())==arc['sha256']
    lapsha=json.loads((ROOT43/'results.json').read_text())['results']['deep']['lap44']['sha256']
    assert sha((ROOT43/'deep-lap.json.out').read_bytes())==lapsha
    old=previous()
    for x in data['late'][:2]:
        assert all(v==x[k] for k,v in old[x['j']-1].items())
    data['late']=old[:41]+data['late']
    assert all(len(rows)==52 for rows in data.values())
    return data

def fill_late(polys):
    rows=inputs45()['late'];v=field;out=[]
    for j,p in enumerate(polys,1):
        assert v==p[0] and set(v)<=active('late',j)
        ini=digest(v)
        end={}
        for w in p:prev.addraw(end,w)
        v={k:x for k,x in end.items() if any(x)}
        prev.field_check(v)
        z=norm(dict(start=ini,end=digest(v),stats=[poly_stats(p),end_stats(v)]))
        assert z['stats'][0][2][1:]==rows[j-1]['rates']['M']
        if j>=42:assert all(rows[j-1][k]==value for k,value in z.items())
        else:out.append(z)
    assert j==43 and len(out)==41
    (ROOT45/'prefix.out').write_text(json.dumps(out,sort_keys=True,separators=(',',':'))+'\n')

def solve(key,projected):
    rows=inputs45()[key]
    r=evaluate(rows,projected)
    print('TRANSFER',key,projected,r['negative'],r['through'],r['failed'],
          [round(float(r['trace'][j*16-1]['b']),8) for j in (20,24,36,43) if len(r['trace'])>=16*j],flush=True)
    (ROOT45/(key+str(int(projected))+'.path')).write_text(json.dumps(r,default=str,sort_keys=True,separators=(',',':'))+'\n')
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    if sys.argv[1]=='prefix':fill_late(rebuild('deep',43))
    else:solve(sys.argv[1],bool(int(sys.argv[2])))

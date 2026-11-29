"""Controls for archive boundaries, fresh execution and independently checked synthesis."""
from pathlib import Path
import copy,hashlib,json,tempfile,zipfile
from types import SimpleNamespace
from unittest.mock import patch
from component_registry import index,lookup,ADAPTERS,ROOT
from component_runtime import run,extract_checked
from component_audit import check

def main():
    tests=0
    assert len(index()['components'])==23 and len(ADAPTERS)==9;tests+=1
    for e in index()['components']:
        assert hashlib.sha256((ROOT/e['archive']).read_bytes()).hexdigest()==e['sha256']
    tests+=1
    for key in ['does_not_exist','ym121_katalog_energija']:
        try:lookup(key)
        except ValueError:tests+=1
        else:raise AssertionError('unreviewed adapter accepted')
    with tempfile.TemporaryDirectory() as tmp:
        base=Path(tmp)
        for member in ['../escape','/absolute','a\\b']:
            p=base/'bad.zip'
            with zipfile.ZipFile(p,'w') as z:z.writestr(member,'bad')
            try:extract_checked(p,base/'extract')
            except ValueError:tests+=1
            else:raise AssertionError('archive escape accepted')
        spec={'kind':'component','component':'ym123_generator_teorija'};work=base/'good';work.mkdir();r=run(spec,work)
        assert check(spec,r,work)['accepted'];tests+=1
        bad=copy.deepcopy(r);bad['certificate']['products']['results.json']['path']='../outside.json'
        assert not check(spec,bad,work)['accepted'];tests+=1
        product=r['certificate']['products']['results.json'];p=work/product['path'];original=p.read_text();data=json.loads(original)
        data['weights'][0]='1';p.write_text(json.dumps(data));bad=copy.deepcopy(r);bad['certificate']['products']['results.json'].update(sha256=hashlib.sha256(p.read_bytes()).hexdigest(),bytes=p.stat().st_size)
        assert not check(spec,bad,work)['accepted'];tests+=1;p.write_text(original)
        operator=work/r['certificate']['operator_file'];raw=operator.read_bytes();operator.write_text('p op psd 1\n-1\n');bad=copy.deepcopy(r);bad['certificate']['operator_sha256']=hashlib.sha256(operator.read_bytes()).hexdigest()
        assert not check(spec,bad,work)['accepted'];tests+=1;operator.write_bytes(raw)
        bad=copy.deepcopy(r);bad['certificate']['steps'][0]['returncode']=1
        assert not check(spec,bad,work)['accepted'];tests+=1
        stale=base/'stale';stale.mkdir()
        with patch('component_runtime.subprocess.run',return_value=SimpleNamespace(returncode=0,stdout=b'',stderr=b'')):
            try:run(spec,stale)
            except RuntimeError as e:assert 'fresh component output missing' in str(e);tests+=1
            else:raise AssertionError('archived output masqueraded as new execution')
    print(json.dumps({'checks':tests,'passed':tests,'scope':'component boundary and evidence controls'}))

if __name__=='__main__':main()

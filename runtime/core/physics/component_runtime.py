"""Source-pinned replay in a fresh directory under the parent global deadline."""
from pathlib import Path,PurePosixPath
import hashlib,importlib.util,json,subprocess,sys,time,zipfile
import sympy as s
from component_registry import ROOT,lookup

def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def extract_checked(archive,target):
    with zipfile.ZipFile(archive) as z:
        total=0
        for item in z.infolist():
            p=PurePosixPath(item.filename);total+=item.file_size
            if p.is_absolute() or '..' in p.parts or '\\' in item.filename:raise ValueError('invalid archive member path')
            if total>300_000_000:raise ValueError('component archive expansion limit')
        z.extractall(target)

def make_generator_bridge(data,path):
    # Construct a finite quadratic matrix from the actual accepted forms/weights.
    accepted=[r for r in data['candidates'] if r['status'] in ['CONSERVED','DISSIPATIVE']]
    L=s.Matrix([[1,-1,0],[-1,2,-1],[0,-1,1]]);K=2*s.eye(3)+3*L;A=s.zeros(3);B=s.zeros(3)
    if len(accepted)!=len(data['weights']):raise ValueError('modal weight count')
    for row,raw in zip(accepted,data['weights']):
        w=s.Matrix(row['w']);coef=s.Rational(raw);M=w*w.T;A+=coef*M*K;B+=coef*M
    H=s.diag(A,B)
    path.write_text('p op psd 6\n'+'\n'.join(' '.join(str(v) for v in H.row(i)) for i in range(6))+'\n')

def run(spec,work):
    key=spec['component'];entry,adapter=lookup(key);archive=ROOT/entry['archive']
    if digest(archive)!=entry['sha256']:raise ValueError('component source hash mismatch')
    missing=[n for n in adapter['requirements'] if importlib.util.find_spec(n) is None]
    if missing:raise RuntimeError('missing dependencies: '+', '.join(missing))
    target=work/'replay';target.mkdir();extract_checked(archive,target);cwd=target/adapter['cwd']
    previous={}
    for name in adapter['products']:
        p=cwd/name
        if p.exists():previous[name]=digest(p);p.unlink()
    steps=[]
    for i,step in enumerate(adapter['steps']):
        argv=[sys.executable if x=='@python' else x for x in step['argv']];start=time.monotonic()
        inp=(cwd/step['stdin']).read_bytes() if step.get('stdin') else None
        result=subprocess.run(argv,cwd=cwd,input=inp,capture_output=True)
        if step.get('stdout'):(cwd/step['stdout']).write_bytes(result.stdout)
        (work/f'step_{i:02d}.log').write_bytes((b'' if step.get('stdout') else result.stdout)+result.stderr)
        steps.append(dict(argv=step['argv'],returncode=result.returncode,seconds=time.monotonic()-start))
        if result.returncode:raise RuntimeError('component step failed: '+' '.join(step['argv'])+'\n'+result.stderr.decode(errors='replace')[-1200:])
    products={}
    for name in adapter['products']:
        p=cwd/name
        if not p.is_file() or not p.stat().st_size:raise RuntimeError('fresh component output missing: '+name)
        products[name]={'path':str(p.relative_to(work)),'sha256':digest(p),'bytes':p.stat().st_size}
    cert=dict(component=key,archive_sha256=entry['sha256'],source_library_version=entry['version_id'],products=products,steps=steps,removed_archived_outputs=previous,
      validation_scope='Source replay plus component-specific audit; original scientific assumptions and synthetic fixtures remain in force')
    if adapter['audit']=='generator':
        make_generator_bridge(json.loads((cwd/'results.json').read_text()),work/'generated_energy.op')
        cert.update(operator_file='generated_energy.op',operator_sha256=digest(work/'generated_energy.op'))
    return dict(status='ARCHIVE_REPLAY',claim=adapter['title']+' — executable CORE adapter',certificate=cert,
      assumptions=['Original source archive unchanged; original licences and assumptions apply','Expected outputs deleted before execution; no old output accepted as a new run',
        'Re-execution of known synthetic fixtures, not a new blind panel or physical validation',
        'All subprocesses share the external CORE process-group deadline']+adapter.get('uses_archived_inputs',[]),
      metrics={'steps_executed':len(steps),'fresh_products':len(products),'native_operator_bridge':adapter['audit']=='generator'})

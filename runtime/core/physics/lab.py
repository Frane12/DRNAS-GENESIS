#!/usr/bin/env python3
"""DRNAS CORE physics integration, 0.3.0-physics.1. Bounded autonomy, explicit evidence."""
import argparse,collections,hashlib,html,json,math,os,signal,sqlite3,subprocess,sys,time,uuid
from pathlib import Path
ROOT=Path(__file__).resolve().parent
VERSION='0.3.0-physics.1'
ENV={**os.environ,'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1','MKL_NUM_THREADS':'1','NUMEXPR_NUM_THREADS':'1'}

def canonical(o):return json.dumps(o,sort_keys=True,separators=(',',':'),ensure_ascii=False)
def digest(o):return hashlib.sha256(canonical(o).encode()).hexdigest()
def source_hash():
    files=list(ROOT.glob('*.py'))+[ROOT/'vendor_provenance.json',ROOT/'component_index.json',ROOT.parent/'core.cpp',ROOT.parent/'operator_verify.py',ROOT.parent/'bin/drnas-core']
    return digest({str(p.relative_to(ROOT.parent)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(files) if p.exists()})
def bounded(command,cwd,seconds):
    if seconds<=0:raise TimeoutError('global budget exhausted')
    p=subprocess.Popen(list(map(str,command)),cwd=cwd,env=ENV,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,start_new_session=True)
    try:
        out,err=p.communicate(timeout=seconds);return p.returncode,out,err
    except subprocess.TimeoutExpired:
        os.killpg(p.pid,signal.SIGKILL);out,err=p.communicate();raise TimeoutError('external process-group deadline')

def plan(suite):
    if suite=='components':
        from component_registry import plan as component_plan
        return component_plan()
    tasks=[{'id':'lorentz','kind':'lorentz'},{'id':'gr_vacuum','kind':'schwarzschild','epsilon':'0'},{'id':'gr_deformation','kind':'schwarzschild','epsilon':'1'}, {'id':'bell','kind':'bell'}, {'id':'schrodinger_N64','kind':'evolution','N':64,'tolerance':1e-4},{'id':'nonrelativistic_limit','kind':'limits'},{'id':'published_measurements','kind':'measurements'}]
    mods=['ym54','ym86','rc5','carnot','dg5','k07'] if suite=='full' else ['ym54','ym86','rc5']
    tasks += [
      {'id':'dimension_planck','kind':'dimensions','names':['hbar','c','G'],'dimensions':[[1,2,-1],[0,1,-1],[-1,3,-2]],'target':[0,1,0]},
      {'id':'vacuum_identifiability','kind':'identifiability','matrix':[[8,1,1],[1,1,1],['1/8',1,1]],'measurement_menu':[[27,1,1],[0,1,0]]},
      {'id':'dispersion_synthesis','kind':'infer','train':[[0,16],[1,17],[4,20],[9,25]],'holdout':[[2,18],[7,23],[25,41]],'max_degree':4}
    ]
    tasks += [{'id':'replay_'+m,'kind':'legacy','module':m} for m in mods]
    if suite=='full':
        from component_registry import plan as component_plan
        tasks += [{'id':'energy_inverse','kind':'energy_inverse'},{'id':'quantum_causality','kind':'causality','cases':4096,'axes':64,'seed':2026112705}]+component_plan()
    return tasks

def report(out,data):
    status=collections.Counter(r['status'] for r in data['results']);rows=[]
    labels={'EXACT_CONDITIONAL':'Točno uz pretpostavke','NUMERICAL_CHECK':'Numerička provjera','COUNTEREXAMPLE_IN_MODEL':'Protuprimjer u modelu','PUBLISHED_DATA_COMPARISON':'Objavljena mjerenja','ARCHIVE_REPLAY':'Ponovljen arhivirani kod','CONDITIONAL_CANDIDATE':'Uvjetni kandidat','CORE_VERIFIED':'CORE certifikat','UNKNOWN':'Neriješeno','TIMEOUT':'Istekao budžet','ERROR':'Pogreška','AUDIT_REJECTED':'Provjera odbijena','AUDIT_LIMIT':'Nedovršena provjera'}
    for r in data['results']:
        rows.append('<tr data-search="'+html.escape((r['id']+' '+r['status']).lower())+'"><td>'+html.escape(r['id'])+'</td><td><span class="pill">'+labels.get(r['status'],r['status'])+'</span></td><td>'+str(round(r['elapsed_s'],3))+' s</td><td><details><summary>Rezultat i pretpostavke</summary><pre>'+html.escape(json.dumps(r,ensure_ascii=False,indent=2))+'</pre></details></td></tr>')
    hist=json.loads((ROOT/'evidence/historical_summary.json').read_text()) if (ROOT/'evidence/historical_summary.json').exists() else {}
    conv=[r for r in data['results'] if r['kind']=='evolution' and r.get('audit',{}).get('accepted')];points=[]
    for r in conv:
        m=r['metrics'];points.append((m['N'],m['error']))
    graph=''
    if len(points)>1:
        points.sort();maxe=max(v for n,v in points);svg=[]
        for i,(n,e) in enumerate(points):
            x=70+i*150;y=180-120*(math.log10(e)-math.log10(min(v for _,v in points)))/(math.log10(maxe)-math.log10(min(v for _,v in points)))
            svg.append(f'<circle cx="{x}" cy="{y:.2f}" r="5" fill="#148779"/><text x="{x}" y="215" text-anchor="middle">N={n}</text><text x="{x}" y="{y-12:.2f}" text-anchor="middle">{e:.3g}</text>')
        graph='<h2>Automatsko preciziranje mreže</h2><p>Razlika prema neovisnoj Fourierovoj evoluciji; okomita skala je logaritamska.</p><svg viewBox="0 0 480 240" role="img" aria-label="Numerička pogreška po mreži">'+''.join(svg)+'</svg>'
    content='''<!doctype html><html lang="hr"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>DRNAS CORE · Fizikalna fuzija</title><style>body{margin:0;background:#f3f1e9;color:#172c36;font:17px/1.55 system-ui}main{max-width:1120px;margin:auto;padding:30px}h1{font-size:clamp(30px,5vw,52px);line-height:1.1}h2{font-size:25px}.eyebrow{letter-spacing:.12em;color:#148779;font-weight:700}.card{background:white;border-radius:14px;padding:24px;margin:20px 0;border:1px solid #d7ded9}.grid{display:flex;gap:14px;flex-wrap:wrap}.metric{flex:1;min-width:150px}.metric b{font-size:32px;display:block}.pill{font-size:13px;padding:6px 8px;background:#e3eee8;border-radius:5px;display:inline-block}table{width:100%;border-collapse:collapse;font-size:14px}td,th{text-align:left;padding:12px 8px;border-bottom:1px solid #e0e7e2;vertical-align:top}pre{max-width:700px;white-space:pre-wrap;overflow-wrap:anywhere;font:12px/1.5 ui-monospace}input{padding:12px;width:90%;border:1px solid #b7c8bf;border-radius:8px}svg{max-width:550px;width:100%}.muted{color:#586c73}a{color:#14766c}</style><main><div class="eyebrow">DRNAS CORE / ISTRAŽIVAČKI LABORATORIJ</div><h1>Relativnost, kvanti i<br>provjerljivo zaključivanje</h1><p>Objedinjeni izvršni sloj postojećeg CORE-a i šest fizikalnih paketa. Verzija '''+VERSION+'''</p><div class="grid"><div class="card metric"><b>'''+str(hist.get('artifacts_read','—'))+'''</b>pregledanih datoteka/paketa</div><div class="card metric"><b>'''+str(len(data['results']))+'''</b>izvedenih zadataka ovog pokretanja</div><div class="card metric"><b>'''+str(sum(r.get('audit',{}).get('accepted',False) for r in data['results']))+'''</b>prihvaćenih provjera</div></div><div class="card"><h2>Što rezultat znači</h2><p>Točni algebraički rezultati vrijede uz navedene pretpostavke. Numeričke simulacije, povijesni zapisi i usporedbe s objavljenim mjerenjima imaju odvojene oznake. Ovdje nije dokazana nova fizikalna teorija, pobijena relativnost niti riješen Yang–Millsov problem.</p><p><b>Stvarni prijenos:</b> YM54 → pronađene Diracove matrice → zasebna algebraička provjera → racionalni operator → izvorni CORE i njegov neovisni provjerivač. Bellov operator također prelazi u CORE-ovu PSD provjeru.</p><p>E² = p²c² + m²c⁴ &nbsp; · &nbsp; H² = (p²c² + m²c⁴)I &nbsp; · &nbsp; R<sub>μν</sub> = 0</p></div><div class="card"><h2>Sloboda koju sustav izvršava</h2><p>Izbor i redoslijed dostupnih metoda, pretraga zadane gramatike, provjera izmijenjenih hipoteza, konstrukcija protuprimjera, povećavanje rezolucije, prijenos rezultata među modulima i trajni zapis provjera. Budžet uključuje provjeru i vanjski prekid cijele grupe procesa.</p><p class="muted">Nema neograničenog izmišljanja algoritama, univerzalnog razumijevanja razgovora ili jamstva da će svaki problem biti riješen. Stara mjerenja nisu novi slijepi testovi. Memorija raspoređuje metode; njezini zapisi nisu dokaz.</p></div><div class="card">'''+graph+'''<h2>Izvedeni zadaci</h2><input id="filter" placeholder="Filtriraj: dirac, bell, replay, TIMEOUT…"><div style="overflow:auto"><table><thead><tr><th>Zadatak</th><th>Status</th><th>Vrijeme</th><th>Dokazni trag</th></tr></thead><tbody>'''+''.join(rows)+'''</tbody></table></div></div><div class="card"><h2>Opseg povijesnog pregleda</h2><p>'''+str(hist.get('unique_text_hashes',0))+''' različitih tekstualnih zapisa i '''+str(hist.get('csv_rows_unique_content',0))+''' redaka CSV datoteka obuhvaćeno je automatskim sadržajnim pregledom. To nisu zasebno potvrđeni pokusi. Nisu dohvaćeni svi udaljeni CI zapisi. Opseg i eventualno izostavljeni sadržaji navedeni su u inventaru pregleda. U paketu je točan inventar s SHA-256 vezama.</p><p>Objavljena mjerenja: <a href="https://doi.org/10.1038/268301a0">Bailey i sur., 1977</a>; <a href="https://arxiv.org/html/1508.05949v1">Hensen i sur., 2015</a>. Usporedba koristi sažete podatke, bez novog prikupljanja mjerenja.</p></div><p class="muted">Samostalan izvještaj bez mrežnih skripti. Pokretanje: '''+html.escape(data['run_id'])+'''</p></main><script>document.querySelector('#filter').oninput=function(){const q=this.value.toLowerCase();document.querySelectorAll('tbody tr').forEach(x=>x.style.display=x.dataset.search.includes(q)?'':'none')}</script></html>'''
    (out/'report.html').write_text(content)

def run_suite(args):
    out=Path(args.out).resolve();out.mkdir(parents=True,exist_ok=True)
    run_id=time.strftime('%Y%m%dT%H%M%S')+'_'+uuid.uuid4().hex[:6];run_dir=out/run_id;run_dir.mkdir()
    mem=Path(args.memory).resolve();mem.parent.mkdir(parents=True,exist_ok=True);db=sqlite3.connect(mem)
    db.execute('create table if not exists episodes(run_id text,task_hash text,kind text,status text,seconds real,payload text,source_hash text)')
    db.execute('create table if not exists facts(hash text primary key,kind text,status text,payload text,assumptions text)');db.commit()
    queue=json.loads(Path(args.task).read_text()) if args.task else plan(args.suite)
    if isinstance(queue,dict):queue=[queue]
    if not isinstance(queue,list) or len(queue)>1000:raise ValueError('task list size')
    for i,t in enumerate(queue):
        t.setdefault('id','task_'+str(i))
        if not isinstance(t['id'],str) or any(c not in 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-' for c in t['id']):raise ValueError('invalid task id')
    seen=set();results=[];deadline=time.monotonic()+args.seconds;frozen=source_hash();started=time.monotonic()
    # Historical observed costs can reorder methods, never change acceptance rules.
    costs={k:cost for k,cost in db.execute('select kind,avg(seconds) from episodes group by kind')}
    if not args.fifo:queue.sort(key=lambda t:costs.get(t['kind'],{'legacy':15,'schwarzschild':3}.get(t['kind'],1)))
    while queue and time.monotonic()<deadline and len(results)<1000:
        spec=queue.pop(0);key=digest(spec)
        if key in seen:continue
        seen.add(key);work=run_dir/(str(len(results)).zfill(3)+'_'+spec['id']);work.mkdir();(work/'task.json').write_text(json.dumps(spec,indent=2))
        begin=time.monotonic();remaining=deadline-begin;cap=min(args.per_task,remaining);r={}
        try:
            rc,stdout,stderr=bounded([sys.executable,ROOT/'lab.py','--worker',work/'task.json',work/'result.json'],ROOT,cap)
            (work/'worker.log').write_text(stdout+stderr)
            if rc:raise RuntimeError(stderr[-1600:] or stdout[-1600:])
            r=json.loads((work/'result.json').read_text())
            left=deadline-time.monotonic()
            if left<=0:r['status']='AUDIT_LIMIT'
            else:
                rc,stdout,stderr=bounded([sys.executable,ROOT/'audit.py',work/'task.json',work/'result.json'],ROOT,min(15,left))
                (work/'audit.log').write_text(stdout+stderr);a=json.loads(stdout);r['audit']=a
                if not a['accepted']:r['proposed_status']=r['status'];r['status']='AUDIT_REJECTED'
        except TimeoutError as e:r={'status':'TIMEOUT','error':str(e)}
        except Exception as e:r={'status':'ERROR','error':str(e)}
        r.update(id=spec['id'],kind=spec['kind'],task_hash=key,source_hash=frozen,elapsed_s=time.monotonic()-begin,work=str(work.relative_to(out)))
        results.append(r);(work/'accepted_result.json').write_text(json.dumps(r,ensure_ascii=False,indent=2))
        db.execute('insert into episodes values(?,?,?,?,?,?,?)',(run_id,key,r['kind'],r['status'],r['elapsed_s'],canonical(r),frozen))
        if r.get('audit',{}).get('accepted'):
            # Labels and assumptions preserved; numerical evidence never becomes theorem memory.
            db.execute('insert or ignore into facts values(?,?,?,?,?)',(digest(r),r['kind'],r['status'],canonical(r),canonical(r.get('assumptions',[]))))
            parent={'parent_task_hash':key,'parent_result_sha256':hashlib.sha256((work/'accepted_result.json').read_bytes()).hexdigest()}
            if r['kind']=='evolution' and r.get('suggested_refinement'):
                n=r['suggested_refinement'];queue.append({'id':'schrodinger_N'+str(n),'kind':'evolution','N':n,'tolerance':spec.get('tolerance',1e-4),**parent})
            if spec['kind']=='legacy' and spec['module']=='ym54':
                v=json.loads((work/'replay_results.json').read_text())['summary54.json']['Dirac'];queue.append({'id':'dirac_from_YM54','kind':'dirac','alpha':v['alpha'],'beta':v['beta'],**parent})
            if r['kind'] in ['dirac','bell']:
                c=r['certificate'];queue.append({'id':'native_'+r['kind'],'kind':'core_gap','source':str(work/c['operator_file']),'sha256':c['operator_sha256'],'claim':'Native CORE '+('finite Dirac gap >=10' if r['kind']=='dirac' else 'PSD upper bound for specified CHSH operator'),**parent})
            if r['kind']=='component' and spec['component']=='ym123_generator_teorija':
                c=r['certificate'];queue.append({'id':'native_generated_energy','kind':'core_gap','source':str(work/c['operator_file']),'sha256':c['operator_sha256'],'claim':'Native CORE PSD proof of the synthesized three-mass quadratic energy at k=2, g=3',**parent})
        db.commit();print(json.dumps({'id':r['id'],'status':r['status'],'seconds':round(r['elapsed_s'],3),'remaining':round(max(0,deadline-time.monotonic()),2)}),flush=True)
        checkpoint={'version':VERSION,'run_id':run_id,'source_hash':frozen,'results':results,'pending':queue,'elapsed_s':time.monotonic()-started,'budget_s':args.seconds}
        (out/'latest.json').write_text(json.dumps(checkpoint,ensure_ascii=False,indent=2))
    db.close();data={'version':VERSION,'run_id':run_id,'source_hash':frozen,'results':results,'pending':queue,'elapsed_s':time.monotonic()-started,'budget_s':args.seconds}
    (run_dir/'summary.json').write_text(json.dumps(data,ensure_ascii=False,indent=2));(out/'latest.json').write_text(json.dumps(data,ensure_ascii=False,indent=2));report(out,data)
    print(json.dumps({'completed':len(results),'pending':len(queue),'statuses':dict(collections.Counter(r['status'] for r in results)),'report':str(out/'report.html')}))
    return 1 if any(r['status'] in ['ERROR','AUDIT_REJECTED'] for r in results) else 0

if __name__=='__main__':
    if len(sys.argv)>1 and sys.argv[1]=='--worker':
        from kernels import run
        p=Path(sys.argv[2]);spec=json.loads(p.read_text());r=run(spec,p.parent);Path(sys.argv[3]).write_text(json.dumps(r,ensure_ascii=False,indent=2,allow_nan=False));sys.exit(0)
    p=argparse.ArgumentParser(description='DRNAS CORE physics integration')
    p.add_argument('--suite',choices=['pilot','full','components'],default='pilot');p.add_argument('--task',help='JSON task or list; see examples');p.add_argument('--out',default=str(ROOT/'results'));p.add_argument('--memory',default=str(ROOT/'state.sqlite'));p.add_argument('--seconds',type=float,default=240);p.add_argument('--per-task',type=float,default=90);p.add_argument('--fifo',action='store_true');p.add_argument('--list-components',action='store_true')
    args=p.parse_args()
    if args.list_components:
        from component_registry import list_components
        print(json.dumps(list_components(),ensure_ascii=False,indent=2));sys.exit(0)
    if not math.isfinite(args.seconds) or not math.isfinite(args.per_task) or not 0<args.seconds<=86400 or not 0<args.per_task<=args.seconds:p.error('budgets must be finite, positive, per-task<=total<=86400')
    sys.exit(run_suite(args))

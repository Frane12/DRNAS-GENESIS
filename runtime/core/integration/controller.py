"""One public task contract for CORE, GENESIS, YM, NEMESIS and NHC."""
import csv,json,sqlite3,sys,time,uuid,math
from pathlib import Path
from fractions import Fraction
from .runtime import CORE,GENESIS,INTEGRATION_VERSION,canonical,digest,execute,sha
from . import autonomy, campaign, registered_replay, research
from .tasks import check_fields, math_request
sys.path.insert(0,str(GENESIS))
from nhc import strict_json

class Controller:
    def __init__(self,out,memory=None):
        self.out=Path(out).resolve();self.out.mkdir(parents=True,exist_ok=True)
        self.memory=Path(memory).resolve() if memory else None
        if self.memory:self.memory.parent.mkdir(parents=True,exist_ok=True)
        self.episodes=self.out/'episodes.sqlite'
    def note(self,task,result):
        if not isinstance(task,dict):return
        with sqlite3.connect(self.episodes,timeout=.25) as db:
            db.execute('create table if not exists episodes (task_hash text, kind text, method text, status text, seconds real)')
            db.execute('insert into episodes values (?,?,?,?,?)',(digest(task),task.get('kind',''),task.get('engine',task.get('module',task.get('mode',''))),result.get('status','UNKNOWN'),result.get('elapsed_s',0)))
    def prove(self,engine,t,work,budget,memory_only=False,adaptive=True):
        taskfile=work/'task.json';taskfile.write_text(canonical(t));left=budget.left()
        args=['@python',str(GENESIS/'run_all.py'),engine,str(taskfile),'--seconds',str(min(600,left*.58)),
              '--nemesis-seconds',str(min(1,left*.06)),'--memory-seconds',str(min(10,left*.12))]
        if adaptive and engine=='reasoning' and t.get('kind')=='nonnegative' and not memory_only:args+=['--adaptive']
        if self.memory:args+=['--memory',str(self.memory)]
        if memory_only:
            if not self.memory:raise ValueError('memory_only requires proof memory')
            args+=['--memory-only']
        st=execute(args,GENESIS,budget,work/'proof_stderr.log',stdout=work/'proof.json')
        raw=(work/'proof.json').read_bytes()
        if len(raw)>8_000_000:raise ValueError('oversized proof receipt')
        r=strict_json(raw)
        if not isinstance(r,dict) or r.get('status') not in ('PASS','UNKNOWN'):raise ValueError('invalid proof receipt')
        # Receipt is fresh output of local trusted NHC, not supplied by the caller.
        r['proof_stage']=st;r['physical_validation']=False
        if self.memory and 'memory' not in r:
            meta=r.get(engine+'_research',{})
            replay=meta.get('source')=='EXACT_MEMORY'
            writes=[x.get('state') for x in meta.get('trace',[]) if x.get('method')=='memory_write']
            r['memory']={'source':'REPLAY' if replay else 'ADAPTIVE','write':'NOT_NEEDED' if replay else 'VERIFIED' if 'VERIFIED' in writes else 'NOT_STORED'}
        return r
    def run(self,task,budget,work=None):
        start=time.monotonic();work=Path(work) if work else self.out/(time.strftime('%Y%m%dT%H%M%S')+'_'+uuid.uuid4().hex[:8]);work.mkdir(parents=True,exist_ok=False)
        (work/'request.json').write_text(canonical(task))
        r={'status':'UNKNOWN','verified_claims':[],'physical_validation':False}
        try:
            k=check_fields(task)
            if k=='core':
                t={x:task[x] for x in ('source_text','mode') if x in task};r=self.prove('core_native',t,work,budget,task.get('memory_only',False))
            elif k=='genesis':r=self.prove(task['engine'],task['task'],work,budget,task.get('memory_only',False),task.get('adaptive',True))
            elif k=='symbolic_research':r=self.symbolic_research(task,work,budget)
            elif k=='critical_bound':
                receipt=work/'critical_bound.json'
                stage=execute(['@python','-m','integration.critical_bound',str((work/'request.json').resolve())],CORE,budget,work/'critical_bound_stderr.log',stdout=receipt)
                if stage['returncode'] or receipt.stat().st_size>8_000_000:raise ValueError('critical-bound worker failed')
                data=strict_json(receipt.read_bytes())
                if type(data) is not dict or data.get('status')!='UNKNOWN':raise ValueError('invalid critical-bound receipt')
                reason='SAMPLED_DATA_ONLY' if data.get('interval_source')=='NONE_SAMPLES_ONLY' else 'CONDITIONAL_INTERVALS_NOT_CERTIFIED'
                r={'status':'UNKNOWN','reason':reason,'research_state':'COMPLETED','verified_claims':[],'physical_validation':False,'memory':{'write':'NOT_STORED'},'critical_bound':data}
            elif k=='genesis_research':r=self.genesis_research(task,work,budget)
            elif k=='ym':r=research.run(task['module'],work/'research',budget)
            elif k=='ym130_bridge':r=self.bridge(task,work,budget)
            elif k=='portfolio':r=self.portfolio(task,work,budget)
            elif k=='navier_stokes':r=self.navier_stokes(task,work,budget)
            elif k=='math':
                engine,inner=math_request(task['task'])
                r=self.prove(engine,inner,work,budget,task.get('memory_only',False))
            elif k=='research_replay':r=registered_replay.run(task['module'],work,budget)
            elif k=='autonomous':
                kind=check_fields(task['problem'])
                cap=task.get('per_attempt_seconds',600)
                if kind in ('portfolio','autonomous','research_campaign') or type(cap) not in (int,float) or not 0<cap<=600:
                    raise ValueError('Invalid autonomous problem or attempt limit')
                if 'target_claim' in task and not campaign.valid_claim(task['target_claim']):
                    raise ValueError('Invalid target claim')
                r=autonomy.run(self,task,work,budget)
            elif k=='research_campaign':
                r=campaign.run(Controller(self.out),task,work,budget)
        except TimeoutError:r.update(status='UNKNOWN',reason='GLOBAL_TIMEOUT')
        except Exception as e:r.update(status='UNKNOWN',reason='ERROR',diagnostic=str(e))
        r.update(integration_version=INTEGRATION_VERSION,request_sha256=digest(task),elapsed_s=time.monotonic()-start,work=str(work))
        try:self.note(task,r)
        except sqlite3.Error:r['history_recorded']=False
        (work/'result.json').write_text(json.dumps(r,indent=2,ensure_ascii=False,allow_nan=False))
        return r
    def symbolic_research(self,task,work,budget):
        require_task=task.get('task')
        if type(require_task) is not dict:raise ValueError('symbolic task object required')
        from .structural_discovery import normalize
        translation=normalize(require_task)
        # Reserve time for the registered exact structural route when applicable.
        grammar_budget=budget.child(budget.left()*(.45 if translation is not None else .75))
        receipt=work/'symbolic_receipt.json'
        stage=execute(['@python','-m','integration.symbolic_research',str((work/'request.json').resolve()),str(work),str(min(600,grammar_budget.left()*.85))],CORE,grammar_budget,work/'symbolic_stderr.log',stdout=receipt)
        if stage['returncode'] or receipt.stat().st_size>8_000_000:
            return {'status':'UNKNOWN','reason':'RESEARCH_OUTPUT_NOT_CERTIFIED','research_state':'STAGE_FAILED','verified_claims':[],'physical_validation':False,'memory':{'write':'NOT_STORED'}}
        data=strict_json(receipt.read_bytes())
        nhc_state='NO_INDEPENDENT_CERTIFICATE'
        # Separate exact audit of original producer candidates, never a parent PASS.
        audit_receipt=work/'polynomial_audit.json'
        data['independent_polynomial_audit']={'status':'UNKNOWN','reason':'NOT_RUN'}
        if data.get('invariant_candidates'):
            try:
                audit_budget=budget.child(budget.left()*(.30 if translation is not None else .90))
                audited=execute(['@python','-m','integration.polynomial_audit',str((work/'request.json').resolve()),str(receipt.resolve())],CORE,audit_budget,work/'polynomial_audit_stderr.log',stdout=audit_receipt)
                if audited['returncode']==0 and audit_receipt.stat().st_size<=2_000_000:
                    independent=strict_json(audit_receipt.read_bytes())
                    if independent.get('request_sha256')==sha(work/'request.json') and independent.get('producer_receipt_sha256')==sha(receipt):
                        data['independent_polynomial_audit']={'status':'COMPLETED',**independent}
                else:
                    data['independent_polynomial_audit']['reason']='WORKER_LIMIT_OR_FAILURE'
            except (TimeoutError,ValueError,OSError):
                data['independent_polynomial_audit']['reason']='AUDIT_UNAVAILABLE'
        if translation is not None:
            structural=dict(translation, status='UNKNOWN', verified_child_claims=[])
            try:
                # No proof-memory access: the normalized child is not the original
                # typed task. Never promote child stability or a parent claim.
                child=Controller(self.out).run(
                    {'kind':'genesis','engine':'discovery','task':translation['normalized_task']},
                    budget.child(budget.left()*.9),work/'structural_discovery')
                structural.update(status=child['status'],reason=child.get('reason'),
                    request_sha256=child['request_sha256'],
                    verified_child_claims=child.get('verified_claims',[]),
                    nemesis=child.get('nemesis'),elapsed_s=child['elapsed_s'],
                    directory='structural_discovery')
                if child['status']=='PASS' and child.get('verified_claims'):
                    nhc_state='NHC_CHILD_CERTIFICATES_ONLY'
            except TimeoutError:
                structural['reason']='GLOBAL_TIMEOUT'
            data['structural_discovery']=structural
        else:
            data['structural_discovery']={'status':'NOT_APPLICABLE','reason':'UNSUPPORTED_TYPED_POLYNOMIAL_DOMAIN'}
        # Parent verdict remains research-only: child certificates bind the
        # rational normalized field, not the parent AST or a physical claim.
        (work/'symbolic_research.json').write_text(json.dumps(data,indent=2,allow_nan=False))
        return {'status':'UNKNOWN','reason':'RESEARCH_OUTPUT_NOT_CERTIFIED','research_state':'COMPLETED','verified_claims':[],'physical_validation':False,'memory':{'write':'NOT_STORED'},'symbolic_research':data,'nemesis':{'state':'LOCAL_EXACT_POLYNOMIAL_COUNTEREXAMPLES_ONLY'},'nhc':{'state':nhc_state}}
    def navier_stokes(self,task,work,budget):
        proof=work/'proof.json'
        args=['@python','-m','integration.ns_job',str((work/'request.json').resolve()),'--seconds',str(budget.left()*0.95)]
        if self.memory:
            args.extend(('--memory',str(self.memory)))
        stage=execute(args,CORE,budget,work/'proof_stderr.log',stdout=proof)
        if stage['returncode'] or proof.stat().st_size>8_000_000:
            raise ValueError('Navier–Stokes worker failed; see proof_stderr.log')
        receipt=strict_json(proof.read_bytes())
        receipt['proof_stage']=stage
        return receipt
    def genesis_research(self,task,work,budget):
        from run_all_research_raw import ENGINES
        from nhc import SUPPORTED
        engine=task.get('engine');inner=task.get('task')
        if engine not in ENGINES or not isinstance(inner,dict):raise ValueError('registered engine and task object required')
        path=work/'research_task.json';path.write_text(canonical(inner))
        output=work/'raw_output.json'
        st=execute(['@python',str(GENESIS/'run_all_research_raw.py'),engine,str(path),'--seconds',str(min(600,budget.left()*.8))],work,budget,work/'research_stderr.log',stdout=output)
        return {'status':'UNKNOWN','verified_claims':[],'physical_validation':False,
                'reason':'RESEARCH_OUTPUT_NOT_CERTIFIED','research_state':'COMPLETED' if st['returncode']==0 else 'STAGE_FAILED',
                'engine':engine,'stages':[st],'raw_output':{'path':str(output),'sha256':sha(output),'bytes':output.stat().st_size},
                'nhc':{'state':'EXPLICIT_PROOF_TASK_REQUIRED' if engine in SUPPORTED else 'NO_REGISTERED_VERIFIER'},
                'nemesis':{'state':'NOT_RUN_RESEARCH_ONLY'},'memory':{'write':'NOT_STORED'}}
    def portfolio(self,task,work,budget):
        tasks=task.get('tasks');cap=task.get('per_task_seconds',30)
        if not isinstance(tasks,list) or not 1<=len(tasks)<=300 or not isinstance(cap,(int,float)) or not math.isfinite(cap) or cap<=0:raise ValueError('portfolio bounds')
        if any(t.get('kind')=='portfolio' for t in tasks):raise ValueError('nested portfolios disabled')
        # History is used only to order calls. It can never establish a claim.
        costs={}
        if self.episodes.exists():
            with sqlite3.connect(self.episodes) as db:
                costs={a:b for a,b in db.execute('select method, avg(seconds) from episodes group by method')}
        queue=sorted(enumerate(tasks),key=lambda z:costs.get(z[1].get('engine',z[1].get('module','')),0))
        results=[];pending=[]
        for pos,(i,t) in enumerate(queue):
            try:left=budget.left()
            except TimeoutError:pending=[x[0] for x in queue[pos:]];break
            res=self.run(t,budget.child(min(cap,left)),work/f'item_{i:03}');results.append({'input_index':i,'result':res})
        return {'status':'COMPLETED_WITH_PENDING' if pending else 'COMPLETED','verified_claims':[], 'physical_validation':False,'results':results,'pending':pending,'policy':'Observed execution cost orders methods only; every claim is reverified.'}
    def bridge(self,task,work,budget):
        n=task.get('max_shapes',2)
        if type(n) is not int or not 1<=n<=16:raise ValueError('max_shapes 1..16')
        replay=research.run('ym130_adaptivno_istrazivanje',work/'native_ym130',budget)
        if replay.get('research_state')!='COMPLETED':return {'status':'UNKNOWN','reason':'YM130_NOT_COMPLETED','research':replay,'verified_claims':[]}
        generated=work/'native_ym130/source/generated.csv'
        if not any(x['path']=='generated.csv' for x in replay.get('fresh_products',[])):raise ValueError('no fresh generated catalogue')
        rows=list(csv.DictReader(generated.open()));selected=[];seen=set();claims=[]
        for row in rows:
            if row['terms'] in seen:continue
            seen.add(row['terms']);terms=[[int(v) for v in term.split(':')] for term in row['terms'].strip(';').split(';')]
            t={'terms':terms,'k':str(Fraction(row['k'])),'omega':str(Fraction(row['w']))}
            slot=work/f'bridge_{len(selected):02}';slot.mkdir()
            a=self.prove('ym_hamiltonian',t,slot,budget)
            # Source row uses degree-2/3 P, so Hessian of k P^2 at the origin vanishes.
            # Check this exact transfer precondition instead of trusting a label.
            transfer=all(type(i) is int and type(j) is int and i>=0 and j>=0 and i+j>=2 for i,j,c in terms)
            child=None
            if a['status']=='PASS' and transfer:
                w2=Fraction(t['omega'])**2;diag=['1',str(w2),'1','1'];source='p op pd 4\n'+'\n'.join(' '.join(diag[i] if i==j else '0' for j in range(4)) for i in range(4))+'\n'
                core_dir=slot/'core_hessian';core_dir.mkdir();child=self.prove('core_native',{'source_text':source},core_dir,budget)
            selected.append({'row_id':row['id'],'generated_catalog_sha256':sha(generated),'source_task':t,'hamiltonian':a,'hessian':child,'transfer_precondition':'P has no terms of degree < 2; Hessian of k P^2 at 0 is zero.'})
            if len(selected)>=n:break
        return {'status':'COMPLETED' if selected and all(s['hamiltonian']['status']=='PASS' and s['hessian'] and s['hessian']['status']=='PASS' for s in selected) else 'UNKNOWN',
                'scope':'Fresh YM130 polynomial candidates: exact energy conservation plus positive finite Hessian at origin. No trajectory, efficiency or physical validity claim.',
                'verified_claims':[], 'physical_validation':False,'research':replay,'transfers':selected}

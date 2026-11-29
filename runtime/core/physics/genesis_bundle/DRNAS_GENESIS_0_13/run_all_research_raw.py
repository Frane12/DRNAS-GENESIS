"""Single offline CLI for retained engines; routing, not cross-engine proof composition."""
import argparse,json,sys,subprocess,tempfile
from pathlib import Path
from autonomous_modules import ENGINE_SCRIPTS
ROOT=Path(__file__).resolve().parent
ENGINES={'core_native':'core_native.py','linear':'run_genesis.py','catalog':'run_catalog.py','field':'run_field.py','advanced':'run_advanced.py','action':'action_search.py','repair':'repair_search.py','synthesis':'synthesize.py','extension':'extend_action.py','mixed':'mixed_action.py','proof':'proof_synthesis.py','sturm':'sturm_control.py','observer':'observer_engine.py','relational':'relational_engine.py','causal':'causal_memory.py','causal4':'causal4.py','backreaction':'backreaction.py','constraint':'constraint_engine.py','junction':'junction_engine.py','perturbation':'perturbation_engine.py','universal':'universal_engine.py','reasoning':'reasoning_engine.py','discovery':'discovery_engine.py','transform':'transform_engine.py','transform_portfolio':'transform_portfolio.py','ym_dimension':'ym_dimension.py','ym_hamiltonian':'ym_hamiltonian.py','ym_tidal':'ym_tidal.py','ym_su2':'ym_su2.py','ym_static_mixture':'ym_static_mixture.py','invariant':'invariant_engine.py','noether':'noether_engine.py','gauge':'gauge_engine.py','nonabelian':'nonabelian_engine.py','product_gauge':'product_engine.py','anomaly':'anomaly_engine.py','spectrum':'spectrum_engine.py','mass':'mass_engine.py','rg':'rg_engine.py','rg2':'rg2_engine.py','structure':'structure_engine.py'}

ENGINES.update(ENGINE_SCRIPTS)

def main():
    p=argparse.ArgumentParser(description='GENESIS 0.27 offline dispatcher');p.add_argument('engine',choices=ENGINES);p.add_argument('task');p.add_argument('--seconds',type=float,default=20);p.add_argument('--budget',type=int,default=2000);p.add_argument('--audit');a=p.parse_args()
    if not 0<a.seconds<=600 or not 1<=a.budget<=100000:p.error('invalid budget')
    path=Path(a.task).resolve()
    if not path.is_file() or path.stat().st_size>2_000_000:p.error('missing or oversized input')
    if a.audit and (not Path(a.audit).is_file() or Path(a.audit).stat().st_size>4_000_000):p.error('missing or oversized certificate')
    args=[sys.executable,str(ROOT/ENGINES[a.engine]),str(path),'--seconds',str(a.seconds),'--budget',str(a.budget)]
    if a.audit:
        cert=str(Path(a.audit).resolve())
        args=[sys.executable,str(ROOT/'audit.py'),str(path),cert] if a.engine=='linear' else args+['--audit',cert]
    try:
        # Outer wall-time cap includes process startup and audit. No shell.
        proc=subprocess.run(args,capture_output=True,text=True,timeout=a.seconds+2)
    except subprocess.TimeoutExpired:
        print(json.dumps({'status':'TIMEOUT','engine':a.engine,'wall_limit_s':a.seconds+2}));return 1
    print(proc.stdout,end='');print(proc.stderr,end='',file=sys.stderr);return proc.returncode
if __name__=='__main__':raise SystemExit(main())

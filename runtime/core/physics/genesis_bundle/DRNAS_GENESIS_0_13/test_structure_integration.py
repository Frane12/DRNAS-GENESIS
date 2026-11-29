"""Actual public-dispatcher, NHC, memory and adversarial tests."""
import copy,json,subprocess,sys,tempfile,unittest
from pathlib import Path
from nhc import assess,digest,SUPPORTED
from memory_firewall import MemoryFirewall
from structure_engine import run
from physics_structure import components
ROOT=Path(__file__).resolve().parent

def row(a,b,sense='<='):return {'a':a,'b':b,'sense':sense}
def t(rows,mode='both'):return {'rows':rows,'mode':mode}
E=t([row({'Ein':1},10),row({'Eout':-1},-12),row({'Eout':1,'Ein':-1},0)],'contradiction')
B=t([row({'dM1':1,'q12':1},0,'='),row({'dM2':1,'q12':-1,'q23':1},0,'='),row({'dM3':1,'q23':-1},0,'=')],'balance')
F=t([row({'T1':1},4),row({'T2':1},4),row({'T1':2,'T2':3},21,'=')],'contradiction')
C=t([row({'x':1},'3/2','='),row({'x':1},2)],'contradiction')

def cli(task,*flags,engine='structure'):
    with tempfile.TemporaryDirectory() as d:
        f=Path(d)/'task.json';f.write_text(json.dumps(task));p=subprocess.run([sys.executable,str(ROOT/'run_all.py'),engine,str(f),'--seconds','10',*flags],capture_output=True,text=True,timeout=25)
        return json.loads(p.stdout)
def proof(task):return run(task)['certificates'][0]
def audited(task,c):return assess('structure',task,[c],10)

class Integration(unittest.TestCase):
    def test_registered(self):self.assertIn('structure',SUPPORTED)
    def test_energy_cli(self):
        r=cli(E,'--nemesis-seconds','2');self.assertEqual(r['verified_claims'][0]['claim'],'AFFINE_INCONSISTENT');self.assertFalse(r['physical_validation'])
    def test_force_cli(self):self.assertEqual(cli(F)['verified_claims'][0]['claim'],'AFFINE_INCONSISTENT')
    def test_balance_cli(self):
        r=cli(B);c=r['verified_claims'][0]['certificate'];self.assertEqual(c['a'],{'dM1':'1','dM2':'1','dM3':'1'});self.assertEqual(c['b'],'0')
    def test_nemesis_feasible(self):
        r=cli(C,'--nemesis-seconds','3');self.assertEqual(r['verified_claims'][0]['claim'],'AFFINE_FEASIBLE_MODEL');self.assertEqual(r['verified_claims'][0]['certificate']['point'],{'x':'3/2'})
    def test_unknown_without_witness(self):self.assertEqual(cli(C,'--nemesis-seconds','0')['status'],'UNKNOWN')
    def test_disconnected(self):self.assertEqual(components([row({'x':1},1),row({'y':1},1),row({'y':-1},-2)]),[[0],[1,2]])
    def test_changed_premise(self):
        c=proof(E);q=copy.deepcopy(E);q['rows'][1]['b']=-8;c['task_sha256']=digest(q);self.assertEqual(audited(q,c)['status'],'UNKNOWN')
    def test_negative_weight(self):
        c=proof(E);c['weights'][0]='-1/3';self.assertEqual(audited(E,c)['status'],'UNKNOWN')
    def test_forged_balance(self):
        c=proof(B);c['a']['dM1']='2';self.assertEqual(audited(B,c)['status'],'UNKNOWN')
    def test_forged_model(self):
        c={'task_sha256':digest(E),'status':'AFFINE_FEASIBLE_MODEL','point':{'Ein':'10','Eout':'12'}};self.assertEqual(audited(E,c)['status'],'UNKNOWN')
    def test_float_refused(self):self.assertEqual(cli(t([row({'x':1.2},1)]))['status'],'UNKNOWN')
    def test_extra_metadata_refused(self):
        c=proof(E);c['physical_validation']=True;self.assertEqual(audited(E,c)['status'],'UNKNOWN')
    def test_exact_rational(self):
        q=t([row({'x':'1/3'},'1/7'),row({'x':'-1/3'},'-2/7')],'contradiction');self.assertEqual(audited(q,proof(q))['status'],'PASS')
    def test_memory_replay_and_poison(self):
        with tempfile.TemporaryDirectory() as d:
            db=Path(d)/'proof.sqlite';r=cli(E,'--memory',str(db),'--nemesis-seconds','0');self.assertEqual(r['memory']['write'],'VERIFIED');rr=cli(E,'--memory',str(db),'--memory-only');self.assertEqual(rr['memory']['source'],'REPLAY');bad=copy.deepcopy(r);bad['verified_claims'][0]['certificate']['weights'][0]='-1';m=MemoryFirewall(db);self.assertEqual(m.remember('structure',E,bad)['status'],'UNKNOWN');self.assertEqual(m.replay('structure',E)['status'],'PASS')
    def test_existing_ym(self):
        r=cli(json.loads((ROOT/'example_ym_dimension.json').read_text()),engine='ym_dimension');self.assertEqual(r['status'],'PASS')
if __name__=='__main__':unittest.main(verbosity=2)

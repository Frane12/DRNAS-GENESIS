"""Adversarial evidence controls and repeatability probe for energy search."""
import copy,json,tempfile
from pathlib import Path
from fractions import Fraction as F
from energy_inverse import search,evaluate,reconstruct
from energy_audit import check,replay

def main():
    spec={'kind':'energy_inverse','grammar':'energy_ports_v1'};tests=0
    with tempfile.TemporaryDirectory() as tmp:
        work=Path(tmp);result=search(spec,work);rows=json.loads((work/'candidates.json').read_text())
        assert check(spec,result,work)['accepted'];tests+=1
        for family,g in result['certificate']['summary']['families'].items():
            row=next(r for r in rows if r['id']==g['best_id'])
            assert replay(row);tests+=1
            for key in ['actual_output','input','environment_input','stock_delta']:
                bad=copy.deepcopy(row);bad['ports'][key]=str(F(bad['ports'][key])+1)
                assert not replay(bad);tests+=1
            bad=copy.deepcopy(row);bad['ports']['working_state_restored']=not bad['ports']['working_state_restored']
            assert not replay(bad);tests+=1
            bad=copy.deepcopy(row);bad['reconstruction']['total_supplied']='0'
            assert not replay(bad);tests+=1
        bad=copy.deepcopy(result);bad['metrics']['total_energy_gain_hits']=1
        assert not check(spec,bad,work)['accepted'];tests+=1
        # Removing a parameter point and updating its file hash cannot pass coverage.
        import hashlib
        original=(work/'candidates.json').read_text();(work/'candidates.json').write_text(json.dumps(rows[:-1]))
        bad=copy.deepcopy(result);bad['certificate']['sha256']=hashlib.sha256((work/'candidates.json').read_bytes()).hexdigest()
        assert not check(spec,bad,work)['accepted'];tests+=1
        (work/'candidates.json').write_text(original)
        # Best pulse sequence re-applied without resetting initial excitation.
        best_id=result['certificate']['summary']['families']['qubit_pulses']['best_id'];best=next(r for r in rows if r['id']==best_id)
        parameters=copy.deepcopy(best['parameters']);repeated=[];p=F(parameters['p'])
        for i in range(6):
            parameters['p']=str(p);ports=evaluate('qubit_pulses',parameters)
            row=dict(id=f'R{i+1}',family='qubit_pulses',parameters=copy.deepcopy(parameters),ports=ports);row['reconstruction']=reconstruct(row)
            assert replay(row);assert F(ports['detail']['final_density'][1])==0;tests+=1
            repeated.append(row);p=F(ports['detail']['final_density'][2])
        win=sum(F(r['ports']['input']) for r in repeated);wout=sum(F(r['ports']['actual_output']) for r in repeated)
        assert p==1 and win==F('153/50') and wout==3;tests+=1
        # Ground-state preparations and zero-motion controls cannot supply free work.
        ground=[r for r in rows if r['family']=='qubit_pulses' and r['parameters']['p']=='0']
        assert len(ground)==625 and all(F(r['ports']['actual_output'])<=F(r['ports']['input']) for r in ground);tests+=1
        report={'accepted':True,'control_assertions':tests,'ground_state_sequences':625,
          'repeated_winner':{'source_id':best_id,'rounds':repeated,'total_input':str(win),'total_output':str(wout),'final_population':str(p),'energy_unit':'gap_energy','state_restored':True},
          'meaning':'Implementation/evidence checks and conditional model replay; no laboratory experiment'}
        target=Path(__file__).parent/'energy_controls.json';target.write_text(json.dumps(report,indent=2))
        print(json.dumps({k:v for k,v in report.items() if k!='repeated_winner'}))

if __name__=='__main__':main()

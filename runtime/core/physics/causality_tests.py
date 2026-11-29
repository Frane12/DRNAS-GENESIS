"""Adversarial controls for no-signalling evidence, using a small fixed panel."""
from pathlib import Path
import tempfile,copy,json,hashlib
import numpy as np
from causality import run
from causality_audit import check

def main():
    with tempfile.TemporaryDirectory() as t:
        w=Path(t);spec={'kind':'causality','cases':32,'axes':8,'seed':11};r=run(spec,w);checks=0
        assert check(spec,r,w)['accepted'];checks+=1
        for field,value in [('standard_max_trace_distance',.5),('standard_violations_above_1e_minus12',1),('nonlinear_basis_pairs',0)]:
            bad=copy.deepcopy(r);bad['metrics'][field]=value;assert not check(spec,bad,w)['accepted'];checks+=1
        for key,value in [('probability_zero_after_X','1/2'),('trace_distance','0')]:
            bad=copy.deepcopy(r);bad['certificate']['exact_witness'][key]=value;assert not check(spec,bad,w)['accepted'];checks+=1
        bad=copy.deepcopy(r);bad['certificate']['postselection']['unconditional_trace_distance']=.5
        assert not check(spec,bad,w)['accepted'];checks+=1
        p=w/r['certificate']['file'];raw=p.read_bytes()
        with np.load(p,allow_pickle=False) as z:data={k:z[k] for k in z.files}
        # A nonlocal SWAP cannot pass as the local-channel evolution in the certificate.
        swap=np.eye(4)[[0,2,1,3]];data['outputs'][0]=swap@data['states'][0]@swap.T
        np.savez_compressed(p,**data);bad=copy.deepcopy(r);bad['certificate']['sha256']=hashlib.sha256(p.read_bytes()).hexdigest()
        assert not check(spec,bad,w)['accepted'];checks+=1
        p.write_bytes(raw)
        with np.load(p,allow_pickle=False) as z:data={k:z[k] for k in z.files}
        data['channels'][0]*=2;np.savez_compressed(p,**data);bad=copy.deepcopy(r);bad['certificate']['sha256']=hashlib.sha256(p.read_bytes()).hexdigest()
        assert not check(spec,bad,w)['accepted'];checks+=1
        try:run({'cases':-1},w)
        except ValueError:checks+=1
        else:raise AssertionError('invalid dimension accepted')
        print(json.dumps({'checks':checks,'passed':checks,'scope':'software evidence and model-boundary controls'}))

if __name__=='__main__':main()

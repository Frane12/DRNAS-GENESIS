import unittest
from plan import lead, refine


def row(t,H,net=-1,warning=False):
    return dict(t=t,H=H,warning=warning,bands={'2':dict(active=True,netZ=net)})


class Screening(unittest.TestCase):
    def test_alignment(self):
        base=[row(0,-1),row(1,1)]
        half=[row(0,-1),row(.5,1),row(1,-1)]
        self.assertEqual(lead([base])['kind'],'RECOVERY')
        self.assertIsNone(lead([base,half]))
        half[-1]=row(1,1)
        self.assertEqual(lead([base,half])['t'],1)
        half[-1]['warning']=True
        self.assertIsNone(lead([base,half]))

    def test_refeed(self):
        seq=[row(0,-1,1),row(1,-1)]
        self.assertEqual(lead([seq])['K'],2)
        seq[0]['bands']['2']['active']=False
        self.assertIsNone(lead([seq]))

    def test_priority(self):
        jobs={'stress_0':dict(n=12,steps=4),'stress_1':dict(n=24,steps=4)}
        reports={k:dict(warning=[],max_tail=0,B_identity_error=0,Z_max_factor=1) for k in jobs}
        self.assertIn('stress_0_time',refine(jobs,reports))
        targets=['stress_1']
        jobs.update(refine(jobs,reports,targets))
        self.assertEqual(jobs['stress_1_time']['steps'],8)
        self.assertIn('stress_1_space',refine(jobs,reports,targets))
        reports['stress_0']['warning']=['SCALE_WARNING']
        self.assertIn('stress_0_space',refine(jobs,reports,targets))

    def test_inconsistent_genesis_stream_rejected(self):
        import json
        import tempfile
        from pathlib import Path
        from capture_run import compute, analyse
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'run'
            result=compute(path,dict(case='tg',n=12,nu='1/10',steps=2,T=.02))
            self.assertLess(result['genesis_scale_error'],1e-8)
            stream=path/'scale_stream.jsonl'
            rows=stream.read_text().splitlines()
            first=json.loads(rows[0])
            first['G']+=1
            rows[0]=json.dumps(first)
            stream.write_text('\n'.join(rows)+'\n')
            with self.assertRaisesRegex(ValueError,'GENESIS scale mismatch'):
                analyse(path,replay=True)

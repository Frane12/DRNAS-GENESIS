import json
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from scan import descend, passes, S
from residual_cache import read_bounds


def verdict(den, ok):
    threshold = 20*S//77
    return dict(den=den, status='PASS' if ok else 'UNKNOWN',
                entry=dict(PASS=True,entry=threshold-1,X=threshold-2,E=1) if ok else None,
                threshold=threshold)


class ScanTest(unittest.TestCase):
    def setUp(self):
        capture=redirect_stdout(StringIO())
        capture.__enter__()
        self.addCleanup(capture.__exit__, None,None,None)
        tmp=TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root=Path(tmp.name)

    def test_stop_first_unknown(self):
        seen=[]
        def attempt(folder,d):
            seen.append(d)
            return verdict(d,d!=5)
        result=descend(self.root,7,0,attempt)
        self.assertEqual(seen,[7,6,5])
        self.assertEqual(result['last_pass'],6)
        self.assertEqual(json.loads((self.root/'last_pass.json').read_text())['den'],6)
        self.assertFalse((self.root/'d4').exists())

    def test_endpoint_one(self):
        state=descend(self.root,2,0,lambda f,d:verdict(d,True))
        self.assertEqual([x['den'] for x in state['steps']],[2,1])
        self.assertEqual(state['status'],'COMPLETE')

    def test_no_pass(self):
        state=descend(self.root,7,0,lambda f,d:verdict(d,False))
        self.assertIsNone(state['last_pass'])
        self.assertFalse((self.root/'last_pass.json').exists())

    def test_equality_is_not_pass(self):
        self.assertFalse(passes(dict(PASS=True,entry=5,X=4,E=1),5))

    def test_error_keeps_prior_certificate(self):
        def attempt(folder,d):
            if d==6:raise RuntimeError('test')
            return verdict(d,True)
        with self.assertRaises(RuntimeError):descend(self.root,7,0,attempt)
        state=json.loads((self.root/'status.json').read_text())
        self.assertEqual((state['last_pass'],state['status']),(7,'ERROR'))
        self.assertFalse((self.root/'d5').exists())

    def test_residual_data(self):
        self.assertEqual(len(read_bounds()),480)

if __name__=='__main__':unittest.main()

import json
from pathlib import Path
import tempfile
import unittest

from capture_run import compute, analyse
from plan import feedback, trial
from shell_balance import balance


def sample(t, high=1.):
    # Synthetic constant global energy and enstrophy, with one internal exchange.
    band = dict(E=high, Z=2*high, Pi=0., D=0., PiZ=0., DZ=0.)
    return dict(t=t, E=4., Z=8., P=1., D=1., cfl_adv=.1, cfl_visc=.1,
                bands={'2':band, '4':dict(band, E=.25, Z=.5)})


def report(tail=0., adv=.1, error=0., flags=()):
    return dict(max_tail=tail, B_identity_error=0., warning=list(flags), Z_max_factor=1.,
                shell_balance=dict(max_adv=adv, max_visc=.2, worst=dict(error=error)))


class ShellFeedback(unittest.TestCase):
    def setUp(self):
        self.jobs={'stress_0':dict(case='tg', n=24, steps=20, nu='1/100', T=.2)}
        self.unsat=dict(cases=[],query=dict(indices=[]))

    def test_partition_and_intermediate_error(self):
        rows=[sample(0.),sample(.5,1.5),sample(1.)]
        ledger=balance(rows, .01)
        self.assertEqual(len(ledger['shells']),3)
        # Net changes vanish at T, but an intermediate discrepancy persists.
        self.assertEqual(ledger['worst']['t'], .5)
        self.assertEqual(ledger['worst']['error'], .125)
        self.assertAlmostEqual(sum(s['Z']['input'] for s in ledger['shells']),1.)
        self.assertAlmostEqual(sum(s['E']['dissipation'] for s in ledger['shells']),.16)
        with self.assertRaises(ValueError):
            balance(rows[::-1], .01)

    def test_tampering_with_same_net_rate(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'run'
            result=compute(path,dict(n=12,nu='1/10',steps=2,T=.02,case='tg'))
            self.assertEqual(len(result['shell_balance']['shells']),7)
            stream=path/'scale_stream.jsonl'
            lines=stream.read_text().splitlines()
            for field in ('cfl_adv','warning','bands'):
                row=json.loads(lines[0])
                if field=='bands':
                    for key in ('PiZ','DZ'):
                        row[field]['2'][key]+=1
                elif field=='warning':
                    row[field]=not row[field]
                else:
                    row[field]+=1
                stream.write_text('\n'.join([json.dumps(row),*lines[1:]])+'\n')
                with self.assertRaisesRegex(ValueError,'scale'):
                    analyse(path,replay=True)

    def test_cfl_precedes_space_and_is_checked_at_new_mesh(self):
        observations={'stress_0':report(.2, .75, flags=['SCALE_WARNING','STEP_WARNING'])}
        decision=feedback(self.jobs,observations,self.unsat)
        self.assertEqual(decision['reason'],'cfl_adv')
        self.assertEqual(decision['next_task']['stress_0_time']['steps'],40)
        self.assertIsNone(trial(dict(self.jobs['stress_0'],nu='1'), 'space'))

    def test_shell_budget_and_no_signal_stop(self):
        decision=feedback(self.jobs,{'stress_0':report(error=.002)},self.unsat)
        self.assertEqual(decision['reason'],'shell_error')
        self.assertIn('stress_0_time',decision['next_task'])
        self.assertFalse(feedback(self.jobs,{'stress_0':report()},self.unsat)['next_task'])

    def test_residual_retries_only_with_gain_and_no_new_violation(self):
        self.jobs['stress_0_space']=dict(self.jobs['stress_0'],n=32)
        def after(child):
            return feedback(self.jobs,{'stress_0':report(.2,flags=['TAIL_WARNING']),
                                      'stress_0_space':child},self.unsat)
        result=after(report(.12,flags=['TAIL_WARNING']))
        self.assertEqual(result['attempts'][0]['state'],'UNRESOLVED')
        self.assertEqual(result['next_task']['stress_0_space_space']['n'],40)
        self.assertFalse(after(report(.19))['next_task'])
        self.assertFalse(after(report(.01))['next_task'])
        regressed=after(report(.12,adv=.7))
        self.assertEqual(regressed['attempts'][0]['introduced'],['cfl_adv'])
        self.assertFalse(regressed['next_task'])

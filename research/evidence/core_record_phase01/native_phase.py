"""Check the two active-record sign cases and the exact change of triad work."""
import argparse
import importlib.util
import json
from pathlib import Path
import subprocess
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('core', type=Path)
    parser.add_argument('checker', type=Path)
    parser.add_argument('out', type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    spec = importlib.util.spec_from_file_location('rational_checker', args.checker)
    checks = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(checks)
    row = checks.row
    # r = W_hhh - viscosity; g = actual growth on a rising record; |mixed| <= c.
    base = [row({'g': 1, 'r': -1, 'mixed': -1}, '='),
            row({'g': -1}), row({'mixed': 1, 'c': -1}), row({'mixed': -1, 'c': -1})]
    positive = base + [row({'r': -1})]
    negative = base + [row({'r': 1})]
    triads = [row({'w': 1, 'a': -1, 'b': -1, 'c': -1}, '='),
              row({'twin': 1, 'a': -1, 'b': 1, 'c': -1}, '=')]
    cases = [
        ('positive_growth_minus_high', positive, {'g': 1, 'r': -1, 'c': -1}, True),
        ('positive_high_minus_growth', positive, {'r': 1, 'g': -1, 'c': -1}, True),
        ('nonpositive_high_growth', negative, {'g': 1, 'c': -1}, True),
        ('triad_change_upper', triads, {'w': 1, 'twin': -1, 'b': -2}, True),
        ('triad_change_lower', triads, {'w': -1, 'twin': 1, 'b': 2}, True),
        ('discard_phase', triads, {'w': 1, 'twin': -1}, False),
    ]
    summary = {}
    for name, premises, coefs, valid in cases:
        out = args.out / name
        out.mkdir(exist_ok=True)
        goal = row(coefs)
        task = {'schema_version': '1.0', 'action': 'execute', 'user_message': 'Provjeri algebarsku implikaciju.',
                'summary': name, 'assumptions': ['Prostorna procjena i frekvencijska potpora dokazuju se zasebno.'],
                'task': {'kind': 'ns_lemma', 'premises': premises, 'conclusion': goal}}
        inp = out / 'input.json'
        inp.write_text(json.dumps(task))
        proc = subprocess.run([sys.executable, str(args.core / 'drnas.py'), '--file', str(inp),
                               '--out', str(out / 'state'), '--seconds', '90'],
                              capture_output=True, text=True, timeout=150, check=True)
        node = json.loads(proc.stdout)['ns_lemma']
        assert node['outcome'] == ('IMPLICATION_PROVED' if valid else 'IMPLICATION_REFUTED')
        cert = node['checked_claim']['certificate']
        checks.audit(premises, goal, cert)
        (out / 'certificate.json').write_text(json.dumps(cert, indent=2)+'\n')
        summary[name] = {k: node[k] for k in ('outcome', 'iterations')}
    (args.out / 'summary.json').write_text(json.dumps(summary, indent=2)+'\n')


if __name__ == '__main__':
    main()

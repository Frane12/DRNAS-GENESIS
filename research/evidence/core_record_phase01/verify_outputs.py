"""Cross-check rational Fourier sums, exact effective volumes and native dispositions."""
import json
from pathlib import Path
import sys


def read(folder, file):
    return json.loads((folder/file).read_text())


def verify(expected, output):
    a, b = [read(folder,'phase-twins.json') for folder in (expected, output)]
    assert a.keys() == b.keys()
    for name in a:
        if name == 'selected_triad_audit':
            assert a[name]['signed_work_by_number_of_marked_modes'] == b[name]['signed_work_by_number_of_marked_modes']
        else:
            assert all(a[name][k] == b[name][k] for k in ('W_raw','positive','G_over_1'))
    a, b = [read(folder,'initial-volume.json') for folder in (expected, output)]
    assert a.keys() == b.keys()
    assert all(a[k]['effective_fraction'] == b[k]['effective_fraction'] for k in a)
    a, b = read(expected,'core-phase.json'), read(output/'native','summary.json')
    assert a.keys() == b.keys()
    assert all(a[k]['outcome'] == b[k]['outcome'] for k in a)


if __name__ == '__main__':
    verify(*map(Path, sys.argv[1:]))

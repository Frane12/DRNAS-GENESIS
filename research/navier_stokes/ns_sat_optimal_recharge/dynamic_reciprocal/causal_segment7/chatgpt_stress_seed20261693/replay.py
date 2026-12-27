"""Rebuild the archived periodic numerical experiment; not a PDE certificate."""
import argparse, hashlib, json, pathlib, subprocess, sys
HERE = pathlib.Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--workdir', type=pathlib.Path, required=True)
parser.add_argument('--through', type=float, default=2.3)
parser.add_argument('--controls', action='store_true', help='Run final local controls sequentially after main chain; high RAM required.')
args = parser.parse_args()
work = args.workdir.resolve()
work.mkdir(parents=True, exist_ok=True)
if any(work.iterdir()):
    parser.error('workdir must be empty; prior checkpoints are never silently reused')
bundle = json.loads((HERE/'sources.json').read_text())
recipe = json.loads((HERE/'recipe.json').read_text())
for name, src in bundle['sources'].items():
    assert hashlib.sha256(src['text'].encode()).hexdigest() == src['sha256']
    # Only output path relocation, preserve actual numerical source.
    (work/name).write_text(src['text'].replace('/tmp/ns_second_', str(work/'ns_second_')).replace('/tmp/ns_angular_', str(work/'ns_angular_')))
def run(stage):
    code,n,dt,t,checkpoint = stage
    cmd = [sys.executable, str(work/code), str(n), str(dt), str(t), str(recipe['seed'])]
    if checkpoint:
        cmd.append(str(work/checkpoint))
    with (work/f'{n}_{dt}_{t}.log').open('w') as log:
        print('Running', ' '.join(cmd), flush=True)
        subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
for stage in recipe['main_chain']:
    if stage[3] <= args.through:
        run(stage)
if args.controls:
    if args.through < 2.0:
        parser.error('--controls requires --through >= 2.0')
    for stage in recipe['local_last_interval_controls']:
        run(stage)

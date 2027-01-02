"""Companion PDF p. 7. Check the stage correction against native terminal modes."""
from evolve import HERE, DY, np, subprocess, Path, sha
from geometry import save
from records import read
import sys

def check(root):
    target=root/'stages.json'
    if target.exists():return
    rows=[r for r in read(root/'clock/N96x1') if r['event']]
    paths=[root/'flow/N96x1'/f"state_t{round(r['t']*1e5):06}.bin" for r in rows]
    if [sha(p.read_bytes()) for p in paths]!=[r['field_sha'] for r in rows]:
        raise ValueError('detached stages')
    source=(DY/'nemesis_refine/dyad_native.cpp').read_text().split('int main(')[0]
    source=source.replace('struct Sim{','struct Sim{ Vec bernoulli;').replace(' project(r);',' bernoulli.resize(F); project(r);').replace(
        '*inv[i];if(mask[i])','*inv[i];if(!bernoulli.empty())bernoulli[i]=v;if(mask[i])')
    if 'bernoulli[i]=v' not in source:raise ValueError('pressure hook')
    (root/'dyad_stage.h').write_text(source)
    subprocess.run(['g++','-std=c++17','-O3','-march=native','-fopenmp','-fno-math-errno',
                    '-I',str(root),str(HERE/'stages.cpp'),'-l:libfftw3_threads.so.3','-l:libfftw3.so.3','-o','stages'],cwd=root,check=True)
    job=subprocess.run([root/'stages',*paths],cwd=root,capture_output=True,check=True)
    a=np.loadtxt(job.stdout.splitlines())
    save(target,dict(end_error=float(job.stderr),stages=a,fields=[r['field_sha'] for r in rows]))

if __name__=='__main__':check(Path(sys.argv[1]).resolve())

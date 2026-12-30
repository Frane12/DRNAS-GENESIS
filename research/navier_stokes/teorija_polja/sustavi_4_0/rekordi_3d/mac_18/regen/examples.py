"""Convert replay and Java audit results to anonymous, offline examples for the phone."""
import csv
import json
import hashlib
import io
import sys
import zipfile
from pathlib import Path
import shutil


def examples(root, dest):
    dest.mkdir(parents=True, exist_ok=True)
    for index,name in enumerate(('base','half')):
        shutil.copyfile(root/(name+'.zip.csv'),dest/f'{index}.csv')
    with (dest/'0.csv').open() as f:
        names=next(csv.reader(f))
    for scene in (7,8):
        directory=root/f'results/phase{scene}'
        j=json.loads((directory/'summary.json').read_text())
        with (directory/'steps.csv').open() as f:
            steps=list(csv.DictReader(f))
        with zipfile.ZipFile(Path(__file__).resolve().parents[1]/f'samples/mac_32_2_0_{scene}.zip') as z:
            feed=list(csv.DictReader(io.TextIOWrapper(z.open("lab/feedback.csv"))))
        with (dest/f'{scene-5}.csv').open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=names,lineterminator='\n')
            w.writeheader()
            for k,(s,y) in enumerate(zip(steps,feed,strict=True)):
                if float(s['t'])!=float(y['t']) and abs(float(s['t'])-float(y['t']))>1e-10:
                    raise ValueError("Phase time grid")
                w.writerow(dict(scope="MAC18_REPLAY_FP64",velocity_sha256=j["source_velocity_sha256"],
                                N=32,scene=scene,nu=j['nu'],k=k,dp_rms=y['dp_rms'],Q4=y['Q4'],
                                Gamma_lab_point=s['Gamma_lab'],Gamma_perp_point=s['Gamma_perp'],
                                shift_fraction=s['shift_fraction'],Gram_rank=s['rank'],C_lo=s['C'],C_hi=s['C'],C_fft=s['C'],W_fft=s['W'],I_perp_lo=s["I_perp"],I_perp_hi=s["I_perp"],
                                **{key:s[key] for key in ('t','U','Z','Y','A','Q','kappa','Dlab','I_lab')}))


    # Equal initial scalar moments, different orientations. Negative scene IDs are
    # offline controls, not additional selectable scenes of the 1.8 integrator.
    from campaign import initial, run
    for i,name in enumerate(('asymmetric','asymmetric_reverse'),4):
        grid,u=initial(24,name)
        start=hashlib.sha256(u.astype('<f8').tobytes()).hexdigest()
        with (dest/f'{i}.csv').open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=names,lineterminator='\n')
            w.writeheader()
            for k,s in enumerate(run(grid,u,.01,.30)):
                w.writerow(dict(scope="MAC18_REPLAY_FP64",velocity_sha256=start,
                                N=24,scene=3-i,nu=grid.nu,k=k,I_perp_lo=s["I_perp"],I_perp_hi=s["I_perp"],
                                Gamma_lab_point=s['Gamma_lab'],
                                Gamma_perp_point=s['Gamma_perp'],shift_fraction=s['shift_fraction'],
                                Gram_rank=s['rank'],C_lo=s['C'],C_hi=s['C'],C_fft=s['C'],W_fft=s['W'],
                                **{key:s[key] for key in ('t','U','Z','Y','A','Q','kappa','Dlab','I_lab')}))


if __name__=="__main__":
    examples(Path(sys.argv[1]),Path("demo"))

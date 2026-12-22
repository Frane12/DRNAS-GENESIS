"""Run canonical WAVE MIX with a new synchronized local alignment observer."""
import argparse, csv, hashlib, json, math, sys
from pathlib import Path
import numpy as np
from signed_alignment import diag
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'ns_research'/'engine'))
import capture_run as cap
from common import save
CASES={"mix64":(64,1500,96),"mix64dt2":(64,3000,96),"mix96":(96,1500,128),"smoke":(12,2,18)}
def canonical_initial(ah):
    n=ah.shape[-1];axis=np.rint(np.fft.fftfreq(n)*n).astype(int); i=np.arange(-3,4)%n
    local=ah[:,i[:,None,None],i[None,:,None],i[None,None,:]]
    eps=float(np.max(abs(ah[:,np.maximum(np.maximum(abs(axis[:,None,None]),abs(axis[None,:,None])),abs(axis[None,None,:]))>3])))
    assert eps<2e-13
    packed=np.stack([np.rint(local.real*1e12),np.rint(local.imag*1e12)]).astype('<i8')
    return dict(rounded_fourier_sha256=hashlib.sha256(packed.tobytes()).hexdigest(),quantization=1e-12,outside_support_max=eps)
def run(out,lane):
    n,steps,nread=CASES[lane]
    T=.004 if lane=='smoke' else 3.
    every=1 if lane=='smoke' else steps//150
    spec=dict(case='mixed',n=n,steps=steps,T=T,nu='1/60',amplitude=4)
    out.mkdir(parents=True,exist_ok=False)
    orig=cap.scale_budget.ScaleCapture
    class Observer(orig):
        def __init__(self,path):
            super().__init__(path);self.j=-1;self.M=0.;self.samples_local=0
            self.path_local=path
            self.stream_local=(path/'handover.jsonl').open('w',buffering=1)
        def observe(self,row,ah,u,w,sw,lap,k,mask,q,dt,nu):
            self.j+=1;self.M=max(self.M,row['Z'])
            if self.j%every==0:
                x=diag(ah,nu,self.M,nread,row)
                x.update(t=row['t'],tau=row['tau'],step=self.j,record_reached=row['Z']==self.M)
                if self.j==0:
                    save(self.path_local/'initial_alignment.json', dict(native_E=row['E'],native_Z=row['Z'],native_P=row['P'],native_D=row['D'],**canonical_initial(ah)))
                    if lane=='smoke':
                        assert abs(x['W3prime_full_reconstruction_defect'])<.1*max(1.,abs(x['W3prime_full']))
                if self.j==0 or abs(row['t']-.6)<1e-10 or abs(row['t']-2.1)<1e-10 or self.j==steps:
                    np.savez_compressed(self.path_local/f'state-{self.j:04d}.npz',v=ah[:,:,:,:n//2+1],n=n,t=row['t'],M=self.M)
                self.stream_local.write(json.dumps(x,allow_nan=False)+'\n');self.samples_local+=1
            super().observe(row,ah,u,w,sw,lap,k,mask,q,dt,nu)
        def finish(self,error):
            self.stream_local.close();save(self.path_local/'handover_status.json',
                dict(complete=error is None and self.j==steps and self.samples_local==steps//every+1,
                     native_last_step=self.j,local_samples=self.samples_local,target_steps=steps,
                     target_T=T,actual_dt=T/steps,local_diagnostic_stride=every,
                     readout=nread,forecast_scope='periodic Galerkin; end need not close final H-positive wave'))
            super().finish(error)
    cap.scale_budget.ScaleCapture=Observer
    try: result=cap.compute(out/'capture',spec)
    finally: cap.scale_budget.ScaleCapture=orig
    save(out/'final.json',result)
    assert len((out/'capture'/'handover.jsonl').read_text().splitlines())==steps//every+1
def main():
    p=argparse.ArgumentParser();p.add_argument('--lane',choices=CASES,required=True);p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();run(a.out,a.lane)
if __name__=='__main__':main()


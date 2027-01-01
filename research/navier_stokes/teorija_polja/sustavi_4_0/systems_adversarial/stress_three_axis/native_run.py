"""Reproduce the finer physical stress replays with the native DRNAS integrator."""
import sys,os
from pathlib import Path
here=Path(__file__).resolve().parent
r=next((x for x in here.parents if (x/'runtime/core/integration/fluid3d/handover/evolve.py').exists()),None)
if r is None:r=Path(os.environ['DRNAS_REPO'])
sys.path[:0]=[str(r/'runtime/core/integration'),str(r/'runtime/core/integration/fluid3d/handover')]
from evolve import run,WORST
n=int(sys.argv[1]);run(here/f'native{n}',WORST/'ic/opt09.npz',n,end=24,sample=.025,dt=.005,cfl=.275,nu=1e-5,threads=3,cloud=4)

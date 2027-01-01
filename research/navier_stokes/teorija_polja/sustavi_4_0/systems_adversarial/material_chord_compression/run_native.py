import os,sys,json
from pathlib import Path
R=Path(os.environ['DRNAS_REPO']);sys.path.insert(0,str(R/'runtime/core/integration/fluid3d/handover'));sys.path.insert(0,str(R/'runtime/core/integration'))
from evolve import run,WORST
n=int(sys.argv[1]);half=bool(int(sys.argv[2]));run(Path(sys.argv[3]),WORST/'ic/opt09.npz',n,end=40 if half else 20,sample=.0125 if half else .025,dt=.005 if half else .01,cfl=.275 if half else .55,threads=3,cloud=12)

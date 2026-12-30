import json
import subprocess
import sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

plan=json.loads(Path("protocol.json").read_text())
root=Path(sys.argv[1]).resolve()
def one(args):
    n,d=args
    folder=root/f'n{n}d{d}'
    folder.mkdir(exist_ok=True,parents=True)
    for name,T,step,save in plan['runs']:
        subprocess.run([root/'series',name,str(n),str(step/d),str(T),str(save),folder/name],check=True)
        print(n,d,name,flush=True)

with ThreadPoolExecutor(max_workers=3) as pool:
    list(pool.map(one,plan['grids']))

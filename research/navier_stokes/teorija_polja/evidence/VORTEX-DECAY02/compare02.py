"""Paired sensitivity to spatial cutoff in the sampled bound."""
from pathlib import Path
import numpy as np
import json
a,b=[np.load(f'cost-lat-{n}-0.005.npy') for n in (128,160)]
x=np.abs(a-b)
out=dict(labels=len(a),grids=[128,160],median_abs_diff=float(np.median(x)),max_abs_diff=float(x.max()),
         p90_abs_diff=float(np.quantile(x,.9)),paired_B=np.column_stack([a,b]).tolist())
Path('compare02.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
print({k:v for k,v in out.items() if k!='paired_B'})

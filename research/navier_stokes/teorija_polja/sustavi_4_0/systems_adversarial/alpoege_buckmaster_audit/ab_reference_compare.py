"""Compare sampled full reference and approximate fields, both independently
evaluated. No interval or all-alpha bounds claimed."""
import numpy as np,json,sys
from pathlib import Path
A=np.load(sys.argv[1] if len(sys.argv)>1 else '/tmp/ab_actual_sample.npy');B=np.load(sys.argv[2] if len(sys.argv)>2 else '/tmp/ab_reference_sample.npy');D=A-B;G=D[...,9:18].reshape(-1,3,3);RB=B[...,9:18].reshape(-1,3,3);S=(RB+RB.transpose(0,2,1))/2
out={'samples':int(np.prod(A.shape[:2])),'state_reference_velocity_gap_max_sample':float(np.linalg.norm(D[...,:3],axis=-1).max()),'state_reference_gradient_op_gap_max_sample':float(np.linalg.norm(G,ord=2,axis=(1,2)).max()),'reference_negative_strain_max_sample':float(-np.linalg.eigvalsh(S).min()),'reference_velocity_max_sample':float(np.linalg.norm(B[...,:3],axis=-1).max()),'per_radius_velocity_gap_max':np.linalg.norm(D[...,:3],axis=-1).max(axis=1).tolist(),'radii':[.5,1,3,10,20,42,60,100,200,1000,10000,59000],'status':'pointwise at alpha=0: no proof of B.47 or B.48, no field pressure assumed for surrogate'}
print(json.dumps(out,indent=2));Path('/tmp/abdeliver/ab_reference_compare.json').write_text(json.dumps(out,indent=2))

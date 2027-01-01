from worst3d import *
from scipy.optimize import minimize
for name in sys.argv[1:]:
 path=Path(name);d=np.load(path);K=int(np.abs(d['modes']).max());g=Mesh([3*K+2]*3,d['lens']);a,m=load_ic(path,g);s=Stage(g,a,1e-4);A=s.A;prod=np.sum(s.omega*mv(A,s.omega),axis=0);idx=np.unravel_index(prod.argmax(),g.shape);x0=np.array(idx)*g.period/g.shape
 # Only nonzero modes are needed for continuous point evaluation.
 active=np.max(abs(a),axis=0)>1e-14;k=g.k[:,active];wt=g.weight[active];w=s.w[:,active];M=(1j*a[:,None,active]*k).reshape(9,-1)
 def f(x):
  phase=wt*np.exp(1j*k.T@x);om=(w@phase).real;G=(M@phase).real.reshape(3,3);return -float(om@sym(G)@om)
 r=minimize(f,x0,method='BFGS',options={'gtol':1e-7});m['marker']=(r.x%g.period).tolist();m['marker_P0']=-r.fun;save_ic(path,g,a,m);print(name,m['marker'],m['marker_P0'],flush=True)

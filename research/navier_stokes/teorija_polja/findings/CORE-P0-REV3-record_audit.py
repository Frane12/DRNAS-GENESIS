"""Archived retained Galerkin tangents; T3 normalized means, not new DNS."""
import numpy as np,json,hashlib,sys
from pathlib import Path
from scipy import fft
from scipy.integrate import simpson
root=Path(sys.argv[1]);m=json.loads((root/'meta.json').read_text());s=np.load(root/'states.npy',mmap_mode='r');tr=np.array(m['trace']);M=m['M'];nu=m['nu'];Y0=tr[0,2]
with (root/'states.npy').open('rb') as f:sha=hashlib.file_digest(f,'sha256').hexdigest()
assert sha==m['hash']; print('authenticated',sha,flush=True)
idx=[0]+[int(np.flatnonzero(tr[:,2]>=2**n*Y0)[0]) for n in [1,2]]+[160]
print('brackets',idx,flush=True)
def panel(i,N,n):
 f=np.rint(fft.fftfreq(N)*N);k=np.array(np.meshgrid(f,f,np.arange(N//2+1),indexing='ij'));k2=np.sum(k*k,axis=0);w=np.full(N//2+1,2.);w[0]=w[-1]=1;ret=np.max(abs(k),axis=0)<=M
 uh=np.zeros((3,N,N,N//2+1),complex);uh[(slice(None),)+np.ix_(np.arange(-M,M+1),np.arange(-M,M+1),np.arange(M+1))]=s[i]
 def dot(a,b):return float(np.sum((a.conj()*b).real*w))
 def curl(a):return 1j*np.cross(k,a,axisa=0,axisb=0,axisc=0)
 def iv(a):return fft.irfftn(a,axes=(-3,-2,-1),norm='forward',workers=2)
 def ft(a):return fft.rfftn(a,axes=(-3,-2,-1),norm='forward',workers=2)
 def project(a):return (a-k*np.divide(np.sum(k*a,axis=0),k2,out=np.zeros_like(a[0]),where=k2>0))*ret
 def force(a):return project(ft(np.cross(iv(a),iv(curl(a)),axisa=0,axisb=0,axisc=0)))
 L=1.5*2**(.4*n);O=3*2**(4*n/9);high=k2>=L*L;hi=k2>=O*O
 b=uh*high;c=curl(b);c2=k2*b;B=dot(b,b);Y=dot(c,c);Z=dot(c2,c2)
 if B<1e-14 or Y<1e-14:return dict(i=i,N=N,n=n,t=float(tr[i,0]),excluded=True,B=B,Y=Y)
 h=dot(b,c);v=c-h/B*b;vv=dot(v,v);alpha=dot(v,c2)/vv if vv>1e-14 else 0;beta=(Y-alpha*h)/B;R=c2-alpha*c-beta*b;D=dot(R,R);rho=D/Z
 H=force(b)*high;Nb=force(uh)*high;mix=Nb-H;ph=dot(c2,H);pm=dot(c2,mix);Hhi=H*hi;Hlo=H*(~hi);zh=dot(c2*hi,c2*hi);phhi=dot(c2,Hhi);phlo=dot(c2,Hlo)
 pN=k2*Nb-alpha*curl(Nb)-beta*Nb;CR=curl(R);renew=dot(R,pN);vis=dot(CR,CR);Ddot=2*(renew-nu*vis)
 bt=Nb-nu*c2;Ddot2=2*dot(R,k2*bt-alpha*curl(bt)-beta*bt)
 return dict(i=i,N=N,n=n,t=float(tr[i,0]),L=L,O=O,E=dot(uh,uh)/2,Yfull=dot(curl(uh),curl(uh)),B=B,Y=Y,Z=Z,D=D,rho=rho,H2=dot(H,H),Hhi2=dot(Hhi,Hhi),Hlo2=dot(Hlo,Hlo),pH=ph,pMix=pm,pHi=phhi,pLo=phlo,Zhi=zh,pN2=dot(pN,pN),renew=renew,vis=vis,Ddot=Ddot,net=2*(ph-nu*Z)/Y,netMix=2*pm/Y,netLo=2*phlo/Y,netHi=2*(phhi-nu*zh)/Y,regforce=rho*dot(H,H)/Y,hiForce=dot(Hhi,Hhi)/Y,errDdot=abs(Ddot-Ddot2),errInv=max(abs(dot(b,H)),abs(dot(c,H))),errR=abs(ph-dot(R,H)),errSplit=abs(ph-phhi-phlo),errEnergy=abs(dot(uh,uh)/2-tr[i,1]))
rows=[]
for n in range(3):
 lo,hi=idx[n:n+2]
 for i in sorted(set(range(lo,hi+1,5))|{hi}):rows.append(panel(i,72,n))
for i,n in [(0,0),(81,0),(81,1),(140,1),(140,2),(160,2)]:rows.append(panel(i,96,n))
ints=[]
for n in range(3):
 rr=[r for r in rows if r['n']==n and r['N']==72 and not r.get('excluded')];t=np.array([r['t'] for r in rr]);a={k:float(simpson([r[k] for r in rr],x=t)) for k in ['net','netHi','netMix','netLo','regforce','hiForce','renew','vis','Ddot','pLo','pHi','pMix']};a.update(n=n,first=rr[0]['i'],last=rr[-1]['i'],D_endpoint=rr[-1]['D']-rr[0]['D'],logY=float(np.log(rr[-1]['Y']/rr[0]['Y'])),D_defect=abs(a['Ddot']-(rr[-1]['D']-rr[0]['D'])),rho_min=min(r['rho'] for r in rr),rho_max=max(r['rho'] for r in rr));a['logY_defect']=abs(a['net']+a['netMix']-a['logY']);ints.append(a)
pairs=[]
for r in rows:
 if r['N']==96 and not r.get('excluded'):
  a=next(x for x in rows if x['N']==72 and x['n']==r['n'] and x['i']==r['i']);pairs.append({k:abs(r[k]-a[k]) for k in ['H2','pH','D','Ddot','pN2','netHi']})
out=dict(scope=__doc__,hash=sha,nu=nu,brackets=idx,rows=rows,integrals=ints,padding_max={k:max(r[k] for r in pairs) for k in pairs[0]},errors={k:max(r[k] for r in rows if not r.get('excluded')) for k in ['errDdot','errInv','errR','errSplit','errEnergy']})
Path(__file__).with_name('record_results.json').write_text(json.dumps(out,indent=2)+'\n');print('summary',ints,out['padding_max'],out['errors'],flush=True)

"""Same accepted rank3 fields, full generated output shells of P' split.
No evolution. Spatial mean Fourier convention. q2=|k|^2, b=Leray(u×ω).
P'=∑ q2 Re(w* b+u* b_t), with wN=b and wν=−ν q2 u.
Leray on b_t can be omitted exactly in the pairing with divergence-free u.
For cubic b_t, padding m>4K prevents alias into original retained |k|∞≤K;
all |b|² generated modes through 2K are represented (and retained).
"""
import numpy as np,scipy.fft as fft,zipfile,io,json,hashlib,sys,resource,csv
path=sys.argv[2] if len(sys.argv)>2 else 'n192_artifact_audit/17764305825.zip';prefix='low-primary/'
tags={'.10':('source_anchor.npz','b3ebb7973fe258454057e7a995e957193e911425712f0c916136de57be689c2f',256),'.11':('segment_00_accepted.npz','c4044b4f24b3102588c094886e6064f4397c41dafc7b44b6c1d13a959092e2df',360)}
edges=np.array([0,1,2,4,8,16,32,64,128,256,512],float)
def read(tag):
 name,sha,m=tags[tag]
 with zipfile.ZipFile(path) as z:
  ck=z.read(prefix+name);assert hashlib.sha256(ck).hexdigest()==sha
  with np.load(io.BytesIO(ck),allow_pickle=False) as a:
   h=a['u'];n=int(a['n']);K=int(a['cut']);nu=float(a['nu']);t=float(a['t'])
  rows=list(csv.DictReader(io.StringIO(z.read(prefix+'segment_00.csv').decode())))
  row=next(r for r in rows if abs(float(r['t'])-t)<1e-12)
 del ck
 assert m>4*K
 def embed(u):
  q=np.zeros((m,m,m//2+1),complex)
  for x,X in [(slice(0,K+1),slice(0,K+1)),(slice(n-K,n),slice(m-K,m))]:
   for y,Y in [(slice(0,K+1),slice(0,K+1)),(slice(n-K,n),slice(m-K,m))]:
    q[X,Y,:K+1]=u[x,y,:K+1]
  return q
 k=np.fft.fftfreq(m,1/m).round();kz=np.fft.rfftfreq(m,1/m).round()
 ks=[k[:,None,None],k[None,:,None],kz[None,None,:]];q2=sum(x*x for x in ks)
 weights=np.where((kz==0)|(kz==m/2),1.,2.)[None,:]
 def inv(x):return fft.irfftn(x,s=(m,)*3,norm='forward',workers=1)
 def fw(x):return fft.rfftn(x,norm='forward',workers=1)
 def cr(a,b,i):
  j=(i+1)%3;l=(i+2)%3
  return a[j]*b[l]-a[l]*b[j]
 uh=[embed(x) for x in h];del h
 u=[inv(x) for x in uh];om=[inv(1j*cr(ks,uh,i)) for i in range(3)]
 # Full quadratic nonlinear field with explicit Leray projection.
 bh=[fw(cr(u,om,i)) for i in range(3)]
 d=ks[0]*bh[0];d+=ks[1]*bh[1];d+=ks[2]*bh[2]
 np.divide(d,q2,out=d,where=q2>0);d[0,0,0]=0
 for i in range(3):bh[i]-=ks[i]*d;bh[i][0,0,0]=0
 del d
 names=['P','Pprime_N_self','Pprime_N_feedback','Pprime_visc_self','Pprime_visc_feedback']
 acc={name:{'retained':np.zeros(len(edges)-1),'generated_outside_retained':np.zeros(len(edges)-1)} for name in names}
 max_b_leak=0.;B_total=B_leak=0.
 # Fourier slab accumulation. P' feedback restricted exactly to u-support;
 # self term uses every b coefficient, including outside retained cube.
 def accumulate(name,values,sl,maskmode):
  q=q2[sl];shell=np.searchsorted(edges**2,q,side='right')-1
  assert shell.min()>=0 and shell.max()<len(edges)-1
  retained=(np.abs(k[sl])[:,None,None]<=K)&(np.abs(k)[None,:,None]<=K)&(kz[None,None,:]<=K)
  vv=values*weights[None,:,:]
  for key,mask in [('retained',retained),('generated_outside_retained',~retained)]:
   if maskmode=='retained' and key!='retained':continue
   acc[name][key]+=np.bincount(shell[mask],weights=vv[mask],minlength=len(edges)-1)
 for i in range(3):
  for a in range(0,m,4):
   sl=slice(a,min(a+4,m));q=q2[sl];ur=uh[i][sl];b=bh[i][sl]
   selfN=q*np.abs(b)**2;prod=q*(ur.conj()*b).real
   accumulate('P',prod,sl,'retained')
   accumulate('Pprime_N_self',selfN,sl,'all')
   accumulate('Pprime_visc_self',-nu*q*prod,sl,'retained')
   gen=(np.abs(k[sl])[:,None,None]<=2*K)&(np.abs(k)[None,:,None]<=2*K)&(kz[None,None,:]<=2*K)
   B_total+=float(np.sum(np.abs(b)**2*weights[None,:,:]))
   B_leak+=float(np.sum(np.abs(b)**2*weights[None,:,:],where=~gen))
 # Build b_t component from one real inverse at a time; no large w/curl(w) arrays.
 def wreal(mode,i):
  if mode=='N':return inv(bh[i])
  return inv(-nu*q2*uh[i])
 def curlwreal(mode,i):
  if mode=='N':return inv(1j*cr(ks,bh,i))
  return inv(-1j*nu*q2*cr(ks,uh,i))
 for mode,dname in [('N','Pprime_N_feedback'),('visc','Pprime_visc_feedback')]:
  for i in range(3):
   j=(i+1)%3;l=(i+2)%3
   wr=wreal(mode,j);prod=wr*om[l];del wr
   wr=wreal(mode,l);prod-=wr*om[j];del wr
   wr=curlwreal(mode,l);prod+=u[j]*wr;del wr
   wr=curlwreal(mode,j);prod-=u[l]*wr;del wr
   hh=fw(prod);del prod
   for a in range(0,m,4):
    sl=slice(a,min(a+4,m));pair=q2[sl]*(uh[i][sl].conj()*hh[sl]).real
    accumulate(dname,pair,sl,'retained')
   del hh
 shells=[]
 for ix in range(len(edges)-1):
  item=dict(k_min=edges[ix],k_max_exclusive=edges[ix+1])
  for key in ['retained','generated_outside_retained']:
   part={name:float(acc[name][key][ix]) for name in names}
   part['Pprime_N']=part['Pprime_N_self']+part['Pprime_N_feedback']
   part['Pprime_visc']=part['Pprime_visc_self']+part['Pprime_visc_feedback']
   part['Pprime_total']=part['Pprime_N']+part['Pprime_visc'];item[key]=part
  item['sum']={name:item['retained'][name]+item['generated_outside_retained'][name] for name in item['retained']}
  shells.append(item)
 totals={name:sum(x['sum'][name] for x in shells) for name in shells[0]['sum']}
 reported=dict(P=float(row['P']),Pprime_N=float(row['Pprime_strain'])+float(row['Pprime_pressure']),Pprime_visc=float(row['Pprime_visc']))
 reported['Pprime_total']=reported['Pprime_N']+reported['Pprime_visc']
 residual={k:totals[k]-v for k,v in reported.items()}
 outer={k:sum(s['generated_outside_retained'][k] for s in shells) for k in shells[0]['sum']}
 return dict(t=t,n=n,K=K,padded=m,nu=nu,sha=sha,shells=shells,totals=totals,reported=reported,residual=residual,outer=outer,B_outside_exact_generated_support=B_leak/B_total,peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
if __name__=='__main__':print(json.dumps(read(sys.argv[1])),flush=True)

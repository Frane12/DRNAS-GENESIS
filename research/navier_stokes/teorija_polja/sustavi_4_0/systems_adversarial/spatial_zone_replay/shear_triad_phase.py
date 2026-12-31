#!/usr/bin/env python3
"""Diagnostic, not a resonance proof. Archived full periodic trajectory replay.
Fixed per-record K, selected ordered donor modes locked using actual archived endpoints.
Full self contraction check, signed complex triad work and actual heat-memory overlap."""
import numpy as np,sys,json,hashlib,pathlib
from scipy import fft
from scipy.integrate import trapezoid
def read_run(d,M=192):
 p=pathlib.Path(d); param=dict(s.split('=',1) for s in (p/'parameters.txt').read_text().splitlines() if '=' in s)
 n=int(param['N']);K=int(param['K']);nu=float(param['nu'])
 h=np.genfromtxt(p/'history.csv',delimiter=',',names=True);rec=np.genfromtxt(p/'records.csv',delimiter=',',names=True);ids=rec['k'].astype(int)
 def read(path):
  a=np.fromfile(path,dtype='<c16').reshape(2*K+1,2*K+1,K+1,4);U=np.zeros((3,n,n,n//2+1),complex)
  q=np.arange(-K,K+1)%n;ix=np.ix_(q,q,np.arange(K+1))
  for i,j in enumerate((2,1,0)):U[i][ix]=a[:,:,:,j]
  return U
 k=np.array(np.broadcast_arrays(fft.fftfreq(n,1/n)[:,None,None],fft.fftfreq(n,1/n)[None,:,None],fft.rfftfreq(n,1/n)[None,None,:]))
 l=np.sum(k*k,axis=0);mask=(np.max(abs(k),axis=0)<=K)&(l>0);wt=np.full(l.shape,2.);wt[:,:,0]=1;wt[:,:,-1]=1
 kfull=np.array(np.meshgrid(*([fft.fftfreq(n,1/n)]*3),indexing='ij')).astype(int)
 lfull=np.sum(kfull*kfull,axis=0); native=(np.max(abs(kfull),axis=0)<=K)&(lfull>0)
 def ip(a,b,w):return float(np.sum(w*np.sum((a.conj()*b).real,axis=0)))
 def pr(g):return (g-k*np.sum(k*g,axis=0)/np.where(l,l,1))*mask
 def FF(v):return fft.rfftn(v,axes=(-3,-2,-1),norm='forward',workers=1)
 def II(v):return fft.irfftn(v,s=(n,n,n),axes=(-3,-2,-1),norm='forward',workers=1)
 def cross(a,b):return np.cross(a,b,axisa=0,axisb=0,axisc=0)
 def N(u):return pr(FF(cross(II(u),II(1j*cross(k,u)))))
 def rhs(u):return N(u)-nu*l*u
 def full(u):return fft.fftn(II(u),axes=(-3,-2,-1),norm='forward',workers=1)
 def coords(idx):return kfull[:,idx[0],idx[1],idx[2]].T
 def sample(f,xyz):return f[:,xyz[:,0]%n,xyz[:,1]%n,xyz[:,2]%n].T
 u=read(p/'record_0.f64');results=[]
 for j in range(len(ids)-1):
  a,b=ids[j:j+2];cut=2**(.4*j);hh=l>cut*cut;high=native&(lfull>cut*cut)
  # Selection uses both archived record endpoints, locked for entire interval.
  f0=full(read(p/f'record_{j}.f64'));f1=full(read(p/f'record_{j+1}.f64'))
  score=np.maximum(np.sum(abs(f0)**2,axis=0),np.sum(abs(f1)**2,axis=0))*lfull
  valid=np.flatnonzero(high); top=valid[np.argsort(score.ravel()[valid])[-M:]]
  donor=coords(np.unravel_index(top,lfull.shape));donor=np.unique(np.vstack([donor,-donor]),axis=0)
  dp=np.repeat(donor,len(donor),axis=0);dq=np.tile(donor,(len(donor),1));dr=dp+dq
  kr=np.sum(dr*dr,axis=1)
  take=(np.max(abs(dr),axis=1)<=K)&(kr>cut*cut)
  dp,dq,dr,kr=[x[take] for x in (dp,dq,dr,kr)]
  # Only wholly selected triples permit all receiver/advector/transported positions.
  dset={tuple(x) for x in donor}; complete=np.array([tuple(x) in dset for x in dr])
  def modeid(x):return ((x[:,0]+K)*(2*K+1)+(x[:,1]+K))*(2*K+1)+x[:,2]+K
  keys=np.sort(np.stack([modeid(dp[complete]),modeid(dq[complete]),modeid(-dr[complete])],axis=1),axis=1)
  gkeys,gidx=np.unique(keys,axis=0,return_inverse=True)
  def groups(z):return np.bincount(gidx,weights=z[complete].real,minlength=len(gkeys))+1j*np.bincount(gidx,weights=z[complete].imag,minlength=len(gkeys))
  GT=[];G_Eerr=[];G_Herr=[]
  # Per complete triple common heat rate; source replacements use FULL high and mixed force.
  sigp=np.sum(dp[complete]**2+dq[complete]**2+dr[complete]**2,axis=1)
  gsig=np.bincount(gidx,weights=sigp)/np.bincount(gidx)
  ampLedger=[]
  phaseLedger=[]
  dc,qc,rc=dp[complete],dq[complete],dr[complete];krc=kr[complete]
  def cg(z):return np.bincount(gidx,weights=z.real,minlength=len(gkeys))+1j*np.bincount(gidx,weights=z.imag,minlength=len(gkeys))
  T=[];P=[];D=[];Q=[];selected=[];store=[];Zerr=[];Yerr=[];ts=h['t'][a:b+1]
  for z in range(a,b+1):
   nn=N(u);v=u*hh;fv=N(v)*hh;pg=ip(v,fv,wt*l);dg=nu*ip(v,v,wt*l*l)
   f=full(v);p1=sample(f,dp);q1=sample(f,dq);r1=sample(f,dr)
   prod=np.cross(p1,1j*np.cross(dq,q1))
   terms=kr*np.sum(np.conj(r1)*prod,axis=1)
   T.append(terms);tg=groups(terms);GT.append(tg)
   p0c,q0c,r0c=p1[complete],q1[complete],r1[complete]
   omega0=1j*np.cross(qc,q0c);prod0=prod[complete]
   def group_source(source):
    fs=full(source);ps=sample(fs,dc);qs=sample(fs,qc);rs=sample(fs,rc)
    dz=krc*(np.sum(rs.conj()*prod0,axis=1)+np.sum(r0c.conj()*np.cross(ps,omega0),axis=1)+np.sum(r0c.conj()*np.cross(p0c,1j*np.cross(qc,qs)),axis=1))
    return cg(dz)
   js=group_source(fv);jm=group_source(nn*hh-fv)
   pairS=tg.conj()*js;pairM=tg.conj()*jm
   ampLedger.append([float(.5*np.sum(abs(tg)**2)),float(pairS.real.sum()),float(pairM.real.sum()),float(-nu*np.sum(gsig*abs(tg)**2))])
   phaseLedger.append([float(np.abs(pairS.imag).sum()),float(np.abs(pairM.imag).sum()),float(np.abs((pairS+pairM).imag).sum())])
   G_Eerr.append(np.max(np.abs(groups(terms/kr))))
   helic=np.sum(np.conj(1j*np.cross(dr,r1))*prod,axis=1)
   G_Herr.append(np.max(np.abs(groups(helic))))
   P.append(pg);D.append(dg);Q.append(pg-dg);selected.append(terms.real.sum())
   Zerr.append(abs(ip(u,u,wt*l)-h['Z'][z]));Yerr.append(abs(2*(ip(u,nn,wt*l)-nu*ip(u,u,wt*l*l))-h['Y'][z]))
   if (z-a)%4==0 or z==b:store.append((float(h['t'][z]),v.copy(),fv.copy()))
   if z==b:
    ref=read(p/f'record_{j+1}.f64');err=np.sqrt(ip(u-ref,u-ref,wt*(1+l)**2)/ip(ref,ref,wt*(1+l)**2))
    break
   dt=h['t'][z+1]-h['t'][z];ff=nn-nu*l*u; g=rhs(u+dt*ff); q=rhs(u+.25*dt*(ff+g));u=pr(u+dt/6*(ff+g+4*q))
  T=np.asarray(T);GT=np.asarray(GT);P=np.asarray(P);D=np.asarray(D);Q=np.asarray(Q);selected=np.asarray(selected)
  realabs=np.abs(T);amps=trapezoid(realabs,x=ts,axis=0);ints=trapezoid(T,x=ts,axis=0)
  amp=float(amps.sum());sumI=float(ints.real.sum());fullI=float(trapezoid(P,x=ts));fullD=float(trapezoid(D,x=ts))
  gamp=trapezoid(abs(GT),x=ts,axis=0);gI=trapezoid(GT,x=ts,axis=0)
  gtotal=float(gamp.sum());completeP=GT.real.sum(axis=1)
  al=np.asarray(ampLedger);pl=np.asarray(phaseLedger)
  ai=trapezoid(al[:,1:],x=ts,axis=0);pi=trapezoid(pl,x=ts,axis=0)
  ampdelta=float(al[-1,0]-al[0,0]);ampclosure=ampdelta-float(ai.sum())
  groupLock=float(abs(gI).sum()/gtotal) if gtotal else None
  groupSigned=float(gI.real.sum()/gtotal) if gtotal else None
  groupCov=float(gI.real.sum()/fullI) if fullI else None
  groupErr=float(trapezoid(abs(completeP-P),x=ts))
  topids=np.argsort(amps)[-10:][::-1]
  top=[]
  for i in topids:
   zz=T[:,i];keep=abs(zz)>.01*np.max(abs(zz));sig=np.sign(zz.real[keep])
   top.append(dict(p=dp[i].tolist(),q=dq[i].tolist(),k=dr[i].tolist(),absI=float(amps[i]),signedI=float(ints[i].real),phase_lock=float(abs(ints[i])/amps[i]) if amps[i] else 0.,sign_changes=int(np.sum(sig[1:]*sig[:-1]<0)),active=int(keep.sum())))
  # Actual pair delays: use nearest sampled time, not assume a constant dt;
  # report range of lag error. Complex per-triad cosine weighted by product of amplitudes.
  delays=[]
  for lag in [0,.075,.15,.3,.6,1.0]:
   vals=[];wts=[];lags=[];mem=[];gc=[];gw=[]
   for ii,(t0,v0,f0) in enumerate(store):
    goal=t0+lag;k1=int(np.argmin([abs(x[0]-goal) for x in store]))
    t1,v1,f1=store[k1]
    if t1<t0-1e-12 or abs(t1-goal)>.04:continue
    ix=int(np.argmin(abs(ts-t0)));iy=int(np.argmin(abs(ts-t1)));z0=T[ix];z1=T[iy]
    g0=GT[ix];g1=GT[iy];gc.append(float(np.sum((g1*g0.conj()).real)));gw.append(float(np.sum(abs(g1)*abs(g0))))
    vals.append(float(np.sum((z1*z0.conj()).real)));wts.append(float(np.sum(abs(z1)*abs(z0))));lags.append(t1-t0)
    # normalized true thermal history source with current enstrophy test, full spectral modes.
    past=np.exp(-nu*l*(t1-t0))*f0;test=l*v1
    norm=np.sqrt(ip(test,test,wt)*ip(past,past,wt))
    if norm>0:mem.append(ip(test,past,wt)/norm)
   delays.append(dict(requested=lag,pairs=len(lags),actual_mean=float(np.mean(lags)) if lags else None,
     actual_range=[float(np.min(lags)),float(np.max(lags))] if lags else None,
     complex_triads_weighted_cos=float(sum(vals)/sum(wts)) if sum(wts)>0 else None,complete_cycle_weighted_cos=float(sum(gc)/sum(gw)) if sum(gw)>0 else None,
     heat_self_to_current_cos_mean=float(np.mean(mem)) if mem else None,
     heat_self_to_current_cos_minmax=[float(np.min(mem)),float(np.max(mem))] if mem else None))
  result=dict(j=j,cut=cut,t=[float(ts[0]),float(ts[-1])],steps=int(b-a),donors=len(donor),ordered_pairs=len(kr),
   integrated_abs_triad_amp=amp,integrated_selected_signed=sumI,integrated_full_self=fullI,integrated_viscosity=fullD,
   integrated_full_Q=fullI-fullD,selected_signed_coverage=sumI/fullI if fullI else None,
   selected_abs_temporal_error=float(trapezoid(abs(selected-P),x=ts)),selected_weighted_phase_lock=float(abs(ints).sum()/amp) if amp else None,
   selected_signed_coherence=sumI/amp if amp else None,
   complete_group_count=len(gkeys),complete_position_count=int(complete.sum()),
   complete_group_abs_amp=gtotal,complete_group_signed=float(gI.real.sum()),
   complete_group_phase_lock=groupLock,complete_group_signed_coherence=groupSigned,
   complete_group_signed_coverage=groupCov,complete_group_abs_temporal_error=groupErr,
   complete_cycle_kinetic_error=float(max(G_Eerr)),complete_cycle_helicity_error=float(max(G_Herr)),
   complete_cycle_amplitude_ledger=dict(initial=float(al[0,0]),end=float(al[-1,0]),delta=ampdelta,high_self_source=float(ai[0]),mixed_source=float(ai[1]),heat=float(ai[2]),closure=float(ampclosure)),
   complete_cycle_phase_action=dict(high_self_abs=float(pi[0]),mixed_abs=float(pi[1]),combined_abs=float(pi[2])),
   imaginary_integral_fraction=float(trapezoid(np.abs(T.imag).sum(axis=1),x=ts)/amp) if amp else None,
   positive_Q_nodes=int(np.sum(Q>0)),full_nodes=len(Q),top10=top,delays=delays,
   checkpoint_H2=float(err),max_Z_err=float(max(Zerr)),max_Y_err=float(max(Yerr)))
  results.append(result)
 return dict(run=d,N=n,K=K,nu=nu,selected_max=M,results=results,sha={f:hashlib.sha256((p/f).read_bytes()).hexdigest() for f in ['record_0.f64','record_1.f64','record_2.f64','history.csv','records.csv']})
if __name__=='__main__':
 M=int(__import__('os').environ.get('TRIAD_DONORS','192'))
 for d in sys.argv[1:]:
  print(json.dumps(read_run(d,M),separators=(',',':')),flush=True)

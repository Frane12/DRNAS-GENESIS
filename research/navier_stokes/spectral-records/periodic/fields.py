from solver import *
import tempfile
def solve(case,source=None):
 stride=4 if case=="hold_dt" else 2
 assert case in CASES 
 N=36 if case=='hold_dt' else int(case[4:])
 M=(N-1)//3
 nu=.0025; dt=.00625 if case=='hold_dt' else .0125
 k=np.array(np.meshgrid(*([np.rint(fft.fftfreq(N)*N)]*2),np.arange(N//2+1),indexing='ij'))
 k2=dot(k,k); mask=(np.max(abs(k),axis=0)<=M)&(k2>0)
 cut=(slice(None),)+np.ix_(np.arange(-M,M+1),np.arange(-M,M+1),np.arange(M+1))
 w=np.full((1,1,N//2+1),2.);w[...,0]=w[...,-1]=1.
 scale=mask/np.maximum(k2,1.)
 def pro(a):return a*mask-k*(dot(k,a)*scale)
 def rhs(v):return pro(rft(cross(inv(v),inv(1j*cross(k,v)))))-nu*k2*v
 x,y,z=np.meshgrid(*([2*np.pi*np.arange(N)/N]*3),indexing='ij')
 v=pro(rft(np.stack([np.sin(y),.2*np.sin(z+.2),np.sin(x)])))
 tic=time.time()
 if source:
  src=pathlib.Path(source)
  meta=json.loads((src/'meta.json').read_text())
  assert meta["case"]==case and meta["nu"]==nu and checksum(src/'states.npy')==meta['hash']
  v[:]=0;v[cut]=np.load(src/'states.npy',mmap_mode='r')[-1]
 else:
  path=ROOT/'start'/case
  path.mkdir(parents=True,exist_ok=True)
  total=round(4/dt)
  arr=np.lib.format.open_memmap(path/'states.npy',mode='w+',dtype='complex128',shape=(total//2+1,)+v[cut].shape)
  trace=[]
  for i in range(total+1):
   if i%2==0:
    arr[i//2]=v[cut]
    trace.append([i*dt,.5*np.sum(inner(v,v)*w),np.sum(inner(v,v)*k2*w),np.max(abs(dot(k,v)))])
   if i==total:break
   a=rhs(v); b=rhs(v+a*dt/2); c=rhs(v+b*dt/2); d=rhs(v+dt*c)
   v=pro(v+dt/6*(a+2*b+2*c+d))
  arr.flush();del arr
  meta=dict(case=case,M=M,N=N,dt=dt,stride=2,nu=nu,hash=checksum(path/'states.npy'),trace=trace)
  (path/'meta.json').write_text(json.dumps(meta))
 path=ROOT/'fields'/case
 path.mkdir(parents=True,exist_ok=True)
 total=round(4/dt)
 arr=np.lib.format.open_memmap(path/'states.npy',mode='w+',dtype='complex128',shape=(total//stride+1,)+v[cut].shape)
 trace=[]
 for i in range(total+1):
  if i%stride==0:
   arr[i//stride]=v[cut]
   trace.append([4+i*dt,.5*np.sum(inner(v,v)*w),np.sum(inner(v,v)*k2*w),np.max(abs(dot(k,v))),np.sum(inner(v,v)*w*k2**2)])
   if i%(20*stride)==0:print(case,round(time.time()-tic,2),np.round(trace[-1],6),flush=True)
  if i==total:break
  a=rhs(v); b=rhs(v+a*dt/2); c=rhs(v+b*dt/2); d=rhs(v+dt*c)
  v=pro(v+dt/6*(a+2*b+2*c+d))
 arr.flush();del arr
 assert np.isfinite(trace).all() and (np.diff(np.array(trace)[:,1])<0).all()
 meta=dict(case=case,M=M,N=N,dt=dt,stride=stride,nu=nu,hash=checksum(path/'states.npy'),trace=trace)
 for f in (path/'meta.json',ROOT/(case+'_continuation.json')):f.write_text(json.dumps(meta))
if __name__=='__main__':solve(sys.argv[1],sys.argv[2] if len(sys.argv)>2 else None)

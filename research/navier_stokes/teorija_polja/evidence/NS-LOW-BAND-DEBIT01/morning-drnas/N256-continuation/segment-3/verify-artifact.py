import subprocess,sys,hashlib,zipfile,io,json,numpy as np,csv
raw=subprocess.check_output(['curl','-fsSL','--retry','2','--max-time','240',sys.argv[1]])
z=zipfile.ZipFile(io.BytesIO(raw))
out={'zip_sha':hashlib.sha256(raw).hexdigest(),'size':len(raw),'files':z.namelist(),'sha':{},'texts':{},'npz':{}}
for n in z.namelist():
 if n.endswith('/'): continue
 out['sha'][n]=hashlib.file_digest(z.open(n),'sha256').hexdigest()
 if n.endswith(('.json','.csv','SHA256SUMS','.md')): out['texts'][n]=z.read(n).decode()
 if n.endswith('.npz'):
  a=np.load(io.BytesIO(z.read(n)),allow_pickle=False)
  out['npz'][n]={k:a[k].item() if a[k].size==1 else [list(a[k].shape),str(a[k].dtype)] for k in a.files}
  if 'h' in a.files:
   h=a['h'];N=h.shape[1];k=np.fft.fftfreq(N,1/N).round();kz=np.fft.rfftfreq(N,1/N).round();ks=[k[:,None,None],k[None,:,None],kz[None,None,:]];k2=sum(v*v for v in ks);mul=np.where((ks[2]==0)|(ks[2]==N/2),1.,2.)/N**6
   norm=sum(abs(x)**2 for x in h)*mul
   E=.5*norm.sum();Z=.5*(norm*k2).sum();nu=float(a['nu']) if 'nu' in a else .00265;D=nu*(norm*k2**2).sum();div=(abs(sum(ks[i]*h[i] for i in range(3)))**2*mul).sum()
   out['npz'][n]['independent']=dict(E=float(E),Z=float(Z),D=float(D),relative_div=float((div/(2*Z))**.5),mask_leak=float(norm[np.logical_or.reduce(np.broadcast_arrays(*(abs(v)>84 for v in ks)))].sum()),tail_D=float((norm*k2**2)[k2>=(.8*84)**2].sum()/(norm*k2**2).sum()),tail_Z=float((norm*k2)[k2>=(.8*84)**2].sum()/(norm*k2).sum()))
print(json.dumps(out))
import numpy as np,zipfile,io,hashlib,sys,json
from scipy import fft
from scipy.integrate import simpson
p=sys.argv[1];nu=1e-8
assert hashlib.sha256(open(p,'rb').read()).hexdigest()=='0607aac186e4c5ca20ace438048ebd4ce31320508b5e7c18b55f995fe3578c06'
z=zipfile.ZipFile(p);files=sorted(fn for fn in z.namelist() if fn.startswith('sample_'))+['last_accepted.npz'];shape=(112,84,168);out=[]
for fn in files:
 a=np.load(io.BytesIO(z.read(fn))); k=a['k'];u=a['u']; assert hashlib.sha256(np.ascontiguousarray(u).view(np.uint8)).hexdigest()==str(a['sha'])
 rho=np.linalg.norm(k,axis=1);rho2=rho*rho; mult=np.where(k[:,2]!=0,2.,1.);s=np.sum(abs(u)**2,axis=0)*mult
 U=s.sum();Z=np.dot(s,rho2);K=Z/nu**2;x=(rho/K)**3
 H=np.dot(s,rho);gap=np.dot(s*rho,(2./9.)*x*x);D=np.dot(s*rho,(4./3.)*x*x)
 ah=np.zeros((3,shape[0],shape[1],shape[2]//2+1),complex);loc=tuple((k[:,j]//d)%shape[j] for j,d in enumerate((3,4,2)));ah[(slice(None),*loc)]=u
 om=np.zeros_like(ah);om[(slice(None),*loc)]=1j*np.cross(k,u.T).T
 v=fft.irfftn(ah,s=shape,axes=(-3,-2,-1),norm='forward',workers=3);w=fft.irfftn(om,s=shape,axes=(-3,-2,-1),norm='forward',workers=3)
 c=np.stack((v[1]*w[2]-v[2]*w[1],v[2]*w[0]-v[0]*w[2],v[0]*w[1]-v[1]*w[0]))
 ch=fft.rfftn(c,axes=(-3,-2,-1),norm='forward',workers=3)[(slice(None),*loc)]
 q=np.real(np.sum(np.conj(u)*ch,axis=0))*mult;transfer=2*np.dot(rho,q);visc=2*nu*np.dot(s,rho**3);Zp=2*np.dot(rho2,q)-2*nu*np.dot(s,rho**4)
 out.append([float(a['t']),Z,rho.max()/K,H,gap,D,transfer,visc, Zp/Z])
rows=np.array(out);tt=rows[:,0];D=rows[:,5];ellprime=rows[:,8];tD=simpson(D*ellprime,x=tt);eD=simpson(D,x=np.log(rows[:,1]/rows[0,1]));tr=simpson(rows[:,6],x=tt);vis=simpson(rows[:,7],x=tt)
print(json.dumps(dict(columns=['t','Z','rho_max_over_k','nu2_Vcrit','nu2_gap','nu2_Dk','nu2_nonlinear_rate','nu2_viscous_cost_rate','dell_dt'],rows=out,nu2_int_Ddell=tD,nu2_int_Ddell_ell_quad=eD,nu2_int_nonlin=tr,nu2_int_visc_cost=vis,ratio=tD/tr,nu2_int_Ddell_trapezoid=np.trapezoid(D*ellprime,x=tt),delta_nu2_Vcrit=rows[-1,3]-rows[0,3],nu2_net=tr-vis),indent=2))

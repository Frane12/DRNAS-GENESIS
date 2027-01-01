"""One diagnostic per stored state. Physical labels, separate moving extrema and marker."""
from evolve import dns, json, np, need, norm, sha, write, Path, time, sys, HERE
from pressure import zones, E
from fluid3d.simultaneous.flow import Mesh, Stage, sym, mv, cross
from scipy import fft
from scipy.ndimage import map_coordinates
import gzip

def dot(a,b):
    return np.einsum('i...,i...->...',a,b)


def matrix(z,a,b):
    x=np.einsum('zk,ik,jk->zij',z.reshape(3,-1),a.reshape(3,-1),b.reshape(3,-1))
    return (x+x.swapaxes(1,2))/(2*a[0].size)


def avg(z,f):
    return np.einsum('zk,ik->zi',z.reshape(3,-1),f.reshape(-1,z[0].size)).reshape(
        (3,)+f.shape[:f.ndim-z.ndim+1])/z[0].size


def safe(a,b):
    return np.divide(a,b,out=np.zeros_like(a),where=b!=0)


def literal(x):
    if isinstance(x,np.ndarray):
        return x.tolist()
    if isinstance(x,np.generic):
        return x.item()
    raise TypeError(type(x).__name__)


def save(path,d):
    tmp=path.with_suffix('.partial')
    raw=json.dumps(d,default=literal,separators=(',',':'),allow_nan=False).encode()
    tmp.write_bytes(gzip.compress(raw,compresslevel=5,mtime=0))
    tmp.replace(path)


def read(path):
    return json.loads(gzip.decompress(Path(path).read_bytes()))


def moment(g,a,b):
    return sym(((a*g.weight)@b.conj().T).real)


def interpolate(g,x,values):
    # Interpolate for the auxiliary cloud only. Marker uses exact Fourier evaluation.
    coords=x.T/g.period[:,None]*np.array(g.shape)[:,None]
    return np.array([map_coordinates(v,coords,order=1,mode='grid-wrap',prefilter=False)
                     for v in values.reshape(-1,*g.shape)])


def cloud_stats(g,s,x,x0,z,f,P):
    # Initial cubature never reclassifies a particle as the maximum moves.
    labels,_=zones(np.prod(np.cos((x0[1:]-x0[0])*g.lens/2)**8,axis=1))
    w=interpolate(g,x[1:],s.omega)
    local=interpolate(g,x[1:],P)[0]
    f_now=interpolate(g,x[1:],f)[0]
    sampled,_=zones(f_now)
    vol=2.4**3/np.prod(g.period)
    return dict(cube_volume=vol,weight=labels.mean(axis=1)*vol,P=avg(labels,local)*vol,
                G=matrix(labels,w,w)*vol/2,label_mae=np.mean(abs(sampled-labels),axis=1),
                sign_positive=avg(labels,(local>0).astype(float))*vol,
                peak_P_point=int(np.argmax(local)+1),peak_P=float(local.max()))


def observe(g,state,x,x0,nu):
    a=state[:3]
    stage=Stage(g,a,nu)
    A,w,u,B=stage.A,stage.omega,stage.u,stage.B
    S=sym(A)
    s=mv(A,w)
    prod=dot(w,s)
    W=stage.w
    z=dot(w,w)/2
    v=-nu*g.real(g.q*W)
    wt=g.real(g.curl(stage.R))
    Dw=wt+mv(B,u)
    res=Dw-s-v
    f=g.real(state[3])
    mu,dmu=zones(f)
    grad=g.real(1j*g.k*state[3])
    ft=-g.real(1j*dot(g.k,g.hat(u*f)))
    err=ft+dot(grad,u)
    leak=dmu*err
    visc_loss=nu*np.einsum('ij...,ij...->...',B,B)
    gz=np.einsum('ij...,i...->j...',B,w)
    flux=nu*dot(grad,gz)
    pair=np.array([[np.mean((mu[b]*dmu[a]-mu[a]*dmu[b])*flux)
                    for b in range(3)] for a in range(3)])
    # G' for all directions, advection cancels for exact labels. Measure both errors.
    G=matrix(mu,w,w)/2
    rad=w*safe(dot(w,Dw),2*z)
    stretch=matrix(mu,w,s)
    mag=matrix(mu,w,rad)
    turn=matrix(mu,w,Dw-rad)
    diffusion=matrix(mu,w,v)
    projection=matrix(mu,w,res)
    dye=matrix(leak,w,w)/2
    euler=matrix(mu,w,wt)+matrix(dmu*ft,w,w)/2
    qerror=euler-mag-turn-dye
    native=moment(g,W,g.curl(stage.R))
    P=dns.P_value(g,stage)
    D=nu*dns.inner(g,a*g.q,a*g.q)
    paxis=np.array([[avg(mu,w[i]*S[i,j]*w[j]) for j in range(3)] for i in range(3)])
    k=np.unravel_index(z.argmax(),g.shape)
    p=np.unravel_index(prod.argmax(),g.shape)
    def peak(idx):
        return dict(x=np.asarray(idx)*g.period/g.shape,P=prod[idx],z=z[idx],mu=mu[(slice(None),)+idx])
    loc=x[0,:,None]
    w0=g.point(W,loc).ravel()
    A0=g.point((1j*a[:,None]*g.k).reshape(9,-1),loc).reshape(3,3)
    mark=dict(x=x[0]%g.period,w=w0,A=A0,P=w0@A0@w0,f=g.point(state[3:4],loc).item())
    density=avg(mu,visc_loss)
    curve=dict(volume=mu.mean(axis=(1,2,3)),P=avg(mu,prod),Pplus=avg(mu,np.maximum(prod,0)),
               axes=paxis.transpose(2,0,1),G=G,stretch=stretch,radial=mag,turn=turn,
               visc=diffusion,projection=projection,mask=dye,quadrature=qerror,rate=euler,
               D=density,exchange=pair,
               diffusion_defect=avg(mu,dot(w,v))+density-pair.sum(0),
               material_leak_rms=np.sqrt(np.mean(err*err)),overshoot=max(0.,f.max()-1.,-f.min()),
               label_tail=np.sum(g.weight*g.edge*abs(state[3])**2)/np.sum(g.weight*abs(state[3])**2),
               projection_rms=np.sqrt(np.mean(dot(res,res))),
               cloud=cloud_stats(g,stage,x,x0,mu,f,prod))
    eigen=np.linalg.eigvalsh(native)
    axis=np.linalg.eigh(G.sum(0))[1][:,-1]
    return dict(marker=mark,omega_peak=peak(k),production_peak=peak(p),G=G.sum(0),rate=native,
                principal=axis,eigen=eigen,P=P,D=D,oriented=E@G.sum(0)@E,scalar_prediction=(P-D)/3,
                directional_rate=E@native@E,zone=curve,
                closure=dict(P=abs(np.mean(prod)-P),G=norm(G.sum(0)-moment(g,W,W)/2),
                    tensor=norm(euler.sum(0)-native),trace=abs(np.trace(native)-P+D),
                    cross=norm(paxis.sum((0,1))-curve['P']),
                    split=norm(mag+turn-stretch-diffusion-projection),visc=abs(density.sum()-D),
                    E=abs(dns.inner(g,a,stage.R)+2*nu*np.trace(G.sum(0)))))


def nodes(folder,output):
    book=json.loads((folder/'run.json').read_text())
    spec=book['spec']
    g=Mesh([spec['N']]*3,spec['lens'])
    x0=np.load(folder/book['rows'][0]['path'])['x']
    start=time.monotonic()
    output.mkdir(exist_ok=True,parents=True)
    for i,r in enumerate(book['rows']):
        path=folder/r['path']
        need(sha(path)==r['sha256'],'changed snapshot')
        dst=output/f'{i:03}.json.gz'
        if dst.exists():
            old=read(dst)
            need(old['solve']==r and old['observer']==sha(Path(__file__)),'changed input')
            continue
        with np.load(path) as data:
            o=observe(g,data['u'],data['x'],x0,spec['nu'])
        save(dst,dict(observer=sha(Path(__file__)),solve=r,**o))
        print(folder.name,i,round(time.monotonic()-start,1),np.round(o['zone']['P'],4),
              round(max(o['closure'].values()),12),flush=True)


if __name__=='__main__':
    nodes(Path(sys.argv[1]),Path(sys.argv[2]))

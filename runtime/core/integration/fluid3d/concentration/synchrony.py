"""Measure both signs of the middle eigenvalue and the unused square (main fba502ab)."""
from timeline import *

def signed(path,expected):
    t,N,a,x=field(path)
    K=a.shape[-1]-1
    j=np.arange(-K,K+1)
    k=np.ix_(j,j,np.arange(K+1))
    s=np.empty((6,N,N,N))
    for ix,(i,l) in enumerate(IJ):
        temp=np.zeros((N,N,N//2+1),complex)
        temp[j[:,None]%N,j[None,:]%N,:K+1]=.5j*(k[i]*a[l]+k[l]*a[i])
        s[ix]=fft.irfftn(temp,s=(N,)*3,norm='forward',overwrite_x=True)
    # Chunk to limit the working set, including simultaneous positive and negative weights.
    totals=np.zeros(4)
    for pack in np.array_split(s.reshape(6,-1),N,axis=1):
        a,b,c,d,e,f=pack
        det=a*b*c+2*d*e*f-a*f*f-b*e*e-c*d*d
        q=a*a+b*b+c*c+2*(d*d+e*e+f*f)
        v=q*np.sqrt(q)
        y=np.divide(-3*np.sqrt(6)*det,v,out=np.zeros_like(v),where=v>0)
        h=2/np.sqrt(6)*np.sin(np.arcsin(np.clip(y,-1,1))/3)
        totals+=np.array([np.sum(v*(h>0)),np.sum(v*(h<0)),np.sum(v*np.maximum(h,0)**3),
                         np.sum(v*np.maximum(-h,0)**3)])
    z,I,C,P,eta=[expected[k] for k in ('Z','I','C','P','eta')]
    pp,pm,ep,em=totals/(I*N**3)
    r=ep**(2/3)
    b=P/(z*C*C)
    w=NU*np.sqrt(C/z)
    star=max(eta,0)/(3*np.sqrt(6)*b)
    W=b*(w-star)**2+2*max(-eta,0)*w/(3*np.sqrt(6))
    return dict(p_plus=pp,p_minus=pm,r_plus=r,r_minus=em**(2/3),
                eta_ceiling=3*np.sqrt(6)*(pp**(2/3)*np.sqrt(r)/2-ep-2*em),
                w=w,w_star=star,b=b,W=W,phi_over_Bdd=max(eta,0)**2/b,
                logZ_rate=C*2*z/NU*(max(eta,0)**2/(54*b)-W),
                t=t,field_sha=sha(path.read_bytes()))

def add_signs(root,lane):
    dest=root/'signed'/lane
    dest.mkdir(exist_ok=True,parents=True)
    for path,r in frames(root,lane):
        out=dest/(path.stem+'.json')
        if out.exists():continue
        row=json.loads((root/'clock'/lane/out.name).read_text())
        d=signed(path,row)
        if abs(d['r_plus']-row['C2']/row['C'])>1e-8 or d['eta_ceiling']<row['eta']-1e-7:
            raise ValueError('signed eigenvalue check')
        save(out,d)
    print(lane,flush=True)

if __name__=='__main__':
    root=Path(sys.argv[1]).resolve()
    for n in (96,64,128,144,160):
        for factor in (1,2):
            lane=f'N{n}x{factor}'
            while not list((root/'clock'/lane).glob('state_t05*.json')) and not list((root/'clock'/lane).glob('state_t049*.json')):
                time.sleep(10)
            # last record may follow t=.50
            while len(list((root/'clock'/lane).glob('*.json')))!=len(frames(root,lane)):
                time.sleep(5)
            add_signs(root,lane)

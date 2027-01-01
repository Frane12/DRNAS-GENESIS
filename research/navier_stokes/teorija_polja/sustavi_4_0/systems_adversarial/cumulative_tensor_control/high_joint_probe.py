import sys,json,numpy as np
from pathlib import Path
src=Path(sys.argv[1]).read_text().split("if __name__=='__main__':")[0]
src=src.replace("DDsum=np.zeros_like(A);Dps=0.","adv=np.zeros_like(A);DDsum=np.zeros_like(A);Dps=0.").replace("DDsum+=DD;Dps+=EP;","adv+=B*v[...,axis,None,None];DDsum+=DD;Dps+=EP;")
src=src.replace(";return out\n    steps=",'''
        actual,_=derivatives(A,D,At+adv);residual,_=derivatives(A,D,EA)
        natural_lam=(2**(record+1)*Z0*Vtor)**2/nu**3
        out['natural_ell_grid_ratio']=float(np.sqrt(nu/natural_lam)/(2*np.pi/PN));out['high_tests']={}
        for kap0 in (1.1,2.5):
            kap=kap0*(z/Z0)**.4;low=pk2<=kap**2
            Al=grad(U*low);Ah=A-Al
            Hess=lambda ph:mat(np.array([[pI(-pk[ii]*pk[jj]*ph)for jj in range(3)]for ii in range(3)]))
            Hl=Hess(ph*low)
            VL=nu*grad(-pk2*U*low);lo=-Al@A-Ah@Al-Hl+VL
            HighB=(-Ah@Ah,-H+Hl,VA-VL)
            g,p,vv=[derivatives(A,D,B)[0] for B in HighB];h=g+p+vv
            L,_=derivatives(A,D,lo)
            qm=2*trprod(Al,A)-trprod(Al,Al);qhh=trprod(Ah,Ah)
            pm=Hess(pF(qm)*pinv*(~low));phh=Hess(pF(qhh)*pinv*(~low))
            dm,_=derivatives(A,D,-pm);dhh,_=derivatives(A,D,-phh)
            mask=r>=np.quantile(r,.99);peak=r>=.75*r.max()
            rec={'closure_relative':float(norm(actual-L-h-residual).max()/max(norm(actual).max(),1e-300)), 'projection_max':float(norm(residual).max()),'high_sup':float(norm(h).max()), 'pressure_split_relative':float(norm(p-dm-dhh).max()/max(norm(p).max(),1e-300))}
            for name,m in [('all',np.ones_like(r,dtype=bool)),('top1pct',mask),('peak',peak)]:
                mean=lambda a:float(np.mean(a[m]))
                rec[name]={'joint_mean':mean(norm(h)),'geom_mean':mean(norm(g)),'pressure_mean':mean(norm(p)),'visc_mean':mean(norm(vv)), 'joint_to_sep':mean(norm(h))/max(mean(norm(g)+norm(p)+norm(vv)),1e-300),'aligned_fraction_GP':mean(fdot(g,p)>0),'aligned_fraction_GV':mean(fdot(g,vv)>0),'aligned_fraction_PV':mean(fdot(p,vv)>0), 'projection_mean':mean(norm(residual)),'signed_tensor':np.mean(h[m],axis=0).tolist(), 'signed_trace_parts':[mean(np.trace(X,axis1=-2,axis2=-1)) for X in (g,p,vv)], 'pressure_mix_trace':mean(np.trace(dm,axis1=-2,axis2=-1)), 'pressure_hh_trace':mean(np.trace(dhh,axis1=-2,axis2=-1)), 'pressure_mix_mean':mean(norm(dm)),'pressure_hh_mean':mean(norm(dhh))}
            Dn=fields(A,natural_lam);hN=sum(derivatives(A,Dn,B)[0] for B in HighB);rec['natural_joint_peak']=float(norm(hN).max())
            out['high_tests'][str(kap0)]=rec
        return out
    steps=''')
exec(src)
res=run(int(sys.argv[2]),float(sys.argv[3]),.16,'exact',nu=.02,sample=float(sys.argv[4]),lam0=50.,pad=4)
print("OUTPUT="+json.dumps({'rows':[dict(t=r['t'],Z=r['Z'],record=r['record'],lambda_scale=r['lambda_scale'],natural_ell_grid_ratio=r['natural_ell_grid_ratio'],high_tests=r['high_tests']) for r in res['rows']]},separators=(',',':')))

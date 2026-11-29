import numpy as np, csv
from scipy.optimize import brentq
from numpy.polynomial.legendre import leggauss
from pathlib import Path
out=Path(__file__).parent
# Synthetic zenith transmission, not measured or MODTRAN. Baseline clear sky.
anchors=np.array([3,5,7,7.8,8,8.4,9,9.4,9.65,9.9,10.3,11,12,12.5,13,13.5,14,16,17,18,19,20,21,22,23,24,25,27,30,35,50])
trans=np.array([.08,.06,.02,.20,.45,.78,.88,.65,.23,.60,.85,.90,.81,.62,.30,.06,.005,.005,.03,.12,.28,.40,.42,.32,.20,.10,.035,.012,.003,.001,.001])
Ta=308.15
scenarios={'suho':.5,'umjereno':1.,'vlazno':2.}
def compute(step=.025, na=64):
    l=np.arange(3+step/2,50,step); lm=l*1e-6
    q,w=leggauss(na); mu=(q+1)/2; aw=w/2*2*mu # hemispherical normalized projected angular weights
    tz=np.interp(l,anchors,trans)
    def M(T): return 2*np.pi*6.62607015e-34*299792458**2/lm**5/np.expm1(.014387768775/(lm*T))*1e-6*step
    Mamb=M(Ta); window=(l>=8)&(l<=13)
    rows=[]
    for sky,depth in scenarios.items():
        sky_eps=1-tz[:,None]**(depth/mu[None,:]); atm=Mamb[:,None]*sky_eps
        def rad(T,kind):
            d=M(T)[:,None]-atm
            if kind=='broad': return np.sum(d*aw)
            if kind=='window': return np.sum(d[window]*aw)
            if kind=='spectral': return np.maximum(d@aw,0).sum()
            if kind=='angular': return np.sum(np.maximum(d,0)*aw)
            raise ValueError(kind)
        for h,solar in [(5,19),(1,19),(1,2),(.2,2),(.2,0),(0,0)]:
            for kind in ['broad','window','spectral','angular']:
                def power(T): return rad(T,kind)-h*(Ta-T)-solar
                if h==solar==0 and kind in ('spectral','angular'):
                    # minimum temperature at which at least one allowed bin has positive cooling
                    sky_eff=sky_eps@aw if kind=='spectral' else sky_eps[:, -1]
                    root=brentq(lambda T: np.max(M(T)/Mamb-sky_eff),100,Ta)
                else: root=brentq(power,100,400)
                rows.append(dict(sky=sky,h=h,solar_Wm2=solar,emitter=kind,delta_K=Ta-root,T_C=root-273.15,P_ambient=power(Ta),P_delta10=power(Ta-10),P_delta20=power(Ta-20),P_delta30=power(Ta-30)))
    return rows
if __name__=='__main__':
    a=compute(); b=compute(.0125,96)
    with open(out/'results.csv','w') as f:
        w=csv.DictWriter(f,fieldnames=a[0]);w.writeheader();w.writerows(a)
    print('cases',len(a),'max refinement delta difference',max(abs(x['delta_K']-y['delta_K']) for x,y in zip(a,b)))
    for r in a:
        if r['emitter'] in ('window','angular'):
            print(r['sky'],r['h'],r['solar_Wm2'],r['emitter'],*(round(r[k],2) for k in ['delta_K','T_C','P_ambient','P_delta20','P_delta30']))

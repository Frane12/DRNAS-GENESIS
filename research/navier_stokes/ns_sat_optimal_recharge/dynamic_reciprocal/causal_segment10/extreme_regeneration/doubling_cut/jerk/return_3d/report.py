import os,sys,json,numpy as np
from scipy.integrate import simpson,cumulative_simpson
KEYS=['t','X','w','Fp','hf','A','Qt','Qrel','Mt','JV','Cv','E','Eb','dF','pm','K','force','force_res','pressure','mem','Z','Zp','Z_defect']
def summarize(fn,sub=1):
    rows=json.load(open(fn)); panels=sorted(set(r['panel'] for r in rows)); W=0.; E0=rows[0]['E']; integ={x:0. for x in ['direct','feedback','rel','jump','d','mem','K','force','Q','Qrel','recharge','vF']}; out=[];prev=None
    for p in panels:
        R=[r for r in rows if r['panel']==p]
        if sub>1:R=[R[i] for i in sorted(set(range(0,len(R),sub))|{len(R)-1})]
        d={k:np.array([r[k] for r in R]) for k in KEYS};t=d['t']; w=d['w'];Wp=W+cumulative_simpson(w,x=t,initial=0)
        if prev is not None:
            dfp=d['Fp'][0]-prev['Fp']
            atom=W*d['hf'][0]*dfp
            integ['jump']+=atom
            # strict left/right endpoint consistency for the same cut.
            out[-1]['Fprime_jump']=float(dfp);out[-1]['atom']=float(atom);out[-1]['right_trace_defect']=float(W*(d['A'][0]-d['hf'][0]*d['Fp'][0])+atom-W*(prev['A']-prev['hf']*prev['Fp']))
        corr=d['dF']-d['pm']; v=d['Fp']*d['hf']; f={'direct':w*(d['A']-v+corr),'feedback':Wp*(d['JV']-2*d['Cv']-d['Qt']+d['Mt'])+w*(-v+corr),'rel':Wp*(d['JV']-2*d['Cv']-d['Qrel'])+w*corr,'d':w*corr,'mem':d['mem'],'K':w*(d['K']-d['pm']),'force':w*(d['force']-v+corr),'Q':Wp*d['Qt'],'Qrel':Wp*d['Qrel'],'recharge':Wp*(d['JV']-2*d['Cv']+d['Mt'])-w*v,'vF':w*v}
        for key,x in f.items():integ[key]+=simpson(x,x=t)
        integ['jump']+=np.sum(.5*(Wp[1:]*d['hf'][1:]+Wp[:-1]*d['hf'][:-1])*np.diff(d['Fp']))
        W=Wp[-1]; prev=R[-1]; a={k:float(q[-1]) for k,q in d.items()}; 
        jf=W*a['A']+integ['feedback'];rel=W*(a['A']-a['Fp']*a['hf'])+integ['rel']+integ['jump'];direct=integ['direct'];storage=a['w']*a['E']-E0+integ['mem']+integ['d'];orig=integ['K']+a['w']*(a['E']-a['Eb'])
        out.append(dict(panel=p,t=a['t'],Z=a['Z'],X=a['X'],pressure=a['pressure'],Fprime_left=a['Fp'],W0A=W*a['A'],terminal_rel=W*(a['A']-a['Fp']*a['hf']),Q=integ['Q'],Qrel=integ['Qrel'],recharge=W*a['A']+integ['recharge'],direct=direct,JF2=jf,relative=rel,storage=storage,original=orig,force=integ['force'],err_JF2=jf-direct,err_R5=rel-direct,err_storage=storage-direct,err_original=orig-direct,err_force=integ['force']-direct,stieltjes=integ['jump'],max_pressure=max(r['pressure'] for r in rows if r['t']<=a['t']+1e-10),max_force_res=max(r['force_res'] for r in rows if r['t']<=a['t']+1e-10),max_Z_defect=max(abs(r['Z_defect']) for r in rows if r['t']<=a['t']+1e-10)))
    return out
if __name__=='__main__':
    data={}
    for fn in sys.argv[1:]:
        data[fn]=summarize(fn); data[fn+' subsampled']=summarize(fn,2)
        print(fn)
        for r in data[fn]:
            print('t=%9.5f X=%7.4f pressure=%9.5g direct=%+.8f JF2=%+.8f R5=%+.8f storage=%+.8f orig=%+.8f forceerr=%+.4g jump=%+.5g atom=%+.5g'%(r['t'],r['X'],r['pressure'],r['direct'],r['JF2'],r['relative'],r['storage'],r['original'],r['err_force'],r.get('Fprime_jump',0),r.get('atom',0)))
    json.dump(data,open('report.json','w'),indent=2)

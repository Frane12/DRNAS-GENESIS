"""Reproduce the extra sensitivity check; no trajectory is NHC-certified."""
import json,numpy as np
from rg2_experiment import inputs,task,flow,ROOT
from rg2_engine import generate
from nhc_verify import check
from collections import Counter

def main():
    out=[];flowrows=[]
    for name,s,p in inputs()[1:3]:
        for n in (3,4):
            for eps in ('1/200','1/100','1/50','1/25'):
                t=task(s,p,n,eps);c=generate(t);assert check('rg2',t,c)['accepted'];out.append(dict(model=name,copies=n,epsilon=eps,certificate=c))
        for eps in ('1/100','1/50','1/25'):
            for y in (.05,.2):
                for l in (.03,.126):
                    t=task(s,p,4,eps);a=flow(t,np.full((4,len(p)),y),l);b=flow(t,np.full((4,len(p)),y),l,method='Radau',tol=2e-9)
                    agree=a['reason']==b['reason'] and abs(a['t']-b['t'])<1e-5 and max(abs(x-z) for x,z in zip(a['g_end'],b['g_end']))<1e-6 and abs(a['lambda_end']-b['lambda_end'])<1e-6
                    flowrows.append(dict(model=name,copies=4,epsilon=eps,y0=y,lambda0=l,flow=a,radau=b,agreement=bool(agree)))
    (ROOT/'rg2_041_sensitivity.json').write_text(json.dumps(dict(exact=out,flow=flowrows,scope='RESEARCH_ONLY_NUMERICAL_NOT_NHC_CERTIFIED'),indent=2)+'\n')
    print('exact certificates:',len(out),'flow agreement:',sum(x['agreement'] for x in flowrows),'/',len(flowrows),'reasons:',Counter((x['epsilon'],x['flow']['reason']) for x in flowrows))
if __name__=='__main__':main()

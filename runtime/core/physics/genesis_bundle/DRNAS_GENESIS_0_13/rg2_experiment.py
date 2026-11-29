"""Reproducible research-only mixed-order flows: 2-loop gauge, 1-loop diagonal Yukawa/quartic.
Numerical observations never enter NHC proof memory. No thresholds, no fit, no full stability proof.
"""
import json, math, time
from pathlib import Path
from collections import Counter,defaultdict
import numpy as np
from scipy.integrate import solve_ivp
from fractions import Fraction as F
from rg2_engine import generate
from nhc_verify import check
from mass_engine import generate as mass
from spectrum_domain import REP
from audit_mass import verify as verify_mass

ROOT=Path(__file__).resolve().parent

def load(name):return json.loads((ROOT/name).read_text())
def inputs():
    a=load('rg_040_results.json')['direct']['summaries']['6/3']['full_mass_candidates']
    sm=load('example_rg_sm.json')['spectrum_task'];s6=load('example_rg_alternative.json')['spectrum_task']
    out=[]
    for name,s in [('SM',sm)]+[(f'ALT{i+1}',s6|{'spectrum':v['fields']}) for i,v in enumerate(a)]:
        t=dict(mode='generic',spectrum_task=s,m2=-2,**{'lambda':1},require_full_mass=False);m=mass(t)
        assert verify_mass(t,m)
        p=sorted([[u[0],j] for block in m['blocks'] for u,j in zip(block['rows'],block['columns'])]);out.append((name,s,p))
    return out

def task(s,p,n,eps='1/100',require='analysis'):return dict(spectrum_task=s,copies=n,epsilon=eps,pairs=p,require=require)

def flow(t,ys,lam,method='DOP853',tol=1e-9,tend=math.log(1e18/173),loops=2):
    cert=generate(t);assert check('rg2',t,cert)['accepted']
    b=np.array(list(map(float,map(F,cert['b'])))); B=np.array([[float(F(x)) for x in r] for r in cert['B']]);D=np.array([[float(F(x)) for x in r] for r in cert['D']]);rows=t['spectrum_task']['spectrum'];h=t['spectrum_task']['higgs_charge'];n=t['copies'];p=t['pairs'];P=len(p)
    # ys may have one copy per row or N independent diagonal copies; gauge D stored for equal N copies.
    ys=np.array(ys,dtype=float);assert ys.shape==(n,P)
    col=np.array([3 if REP[rows[i][0]][0] else 1 for i,j in p]);gy=np.array([3*((rows[i][1]/(2*h))**2+(rows[j][1]/(2*h))**2) for i,j in p]);gc=np.where(col==3,8.,0.);cross=np.zeros((P,P))
    for a,(i,j) in enumerate(p):
        for k,(ii,jj) in enumerate(p):
            if i==ii and a!=k:cross[a,k]=1
    K=16*math.pi**2;limit=math.sqrt(K*float(F(t['epsilon'])));d0=D/n
    def rhs(_,v):
        g=v[:3];y=v[3:-1].reshape(n,P);l=v[-1];g2=g*g;y2=y*y
        Tr=float(np.sum(y2*col));Tr4=float(np.sum(y2*y2*col))
        dg=g**3/K*(b+((B@g2-y2.sum(axis=0)@d0)/K if loops==2 else 0))
        dy=y/K*(1.5*(y2-y2@cross.T)+Tr-gy*g2[0]-2.25*g2[1]-gc*g2[2])
        dl=(24*l*l+l*(4*Tr-9*g2[1]-3*g2[0])-2*Tr4+3/8*(2*g2[1]**2+(g2[1]+g2[0])**2))/K
        return np.r_[dg,dy.ravel(),dl]
    def zero(_,v):return v[-1]
    def strong(_,v):return limit-max(abs(v[:-1]))
    def quartic(_,v):return 1-v[-1]
    for ev in (zero,strong,quartic):ev.terminal=True;ev.direction=-1
    sol=solve_ivp(rhs,(0,tend),np.r_[[.36,.65,1.16],ys.ravel(),lam],method=method,rtol=tol,atol=tol/100,max_step=.5,events=(zero,strong,quartic))
    why='WINDOW' if sol.success and sol.t[-1]>=tend-1e-8 else next((z for z,e in zip(('LAMBDA_ZERO','COUPLING_LIMIT','QUARTIC_LIMIT'),sol.t_events) if len(e)), 'NUMERICAL_STOP')
    return {'reason':why,'t':float(sol.t[-1]),'log10_mu':float(math.log10(173)+sol.t[-1]/math.log(10)),'lambda_end':float(sol.y[-1,-1]),'g_end':sol.y[:3,-1].tolist(),'y_max_end':float(np.max(abs(sol.y[3:-1,-1]))),'lambda_min_sampled':float(np.min(sol.y[-1]))}

def main():
    data=inputs();records=[];start=time.monotonic()
    # Two inequivalent alternative charge profiles and SM. Color conjugate flows are equivalent for chosen ansatz.
    for name,s,p in data[:3]:
        for n in range(1,7):
            t=task(s,p,n)
            for y in [.05,.2,.4,.6,.8,.93]:
                for l in [.03,.126,.25]:
                    ys=np.full((n,len(p)),y)
                    a=flow(t,ys,l,loops=2);b=flow(t,ys,l,method='Radau',loops=2,tol=2e-9);c=flow(t,ys,l,loops=1)
                    agree=a['reason']==b['reason'] and abs(a['t']-b['t'])<1e-5 and abs(a['lambda_end']-b['lambda_end'])<1e-6 and max(abs(x-y) for x,y in zip(a['g_end'],b['g_end']))<1e-6
                    records.append(dict(model=name,copies=n,y0=y,lambda0=l,one_loop=c,two_loop=a,radau=b,agreement=bool(agree)))
            print(name,n,Counter(r['two_loop']['reason'] for r in records if r['model']==name and r['copies']==n),flush=True)
    # physically motivated SM control with one top-like coupling, other couplings zero (not a full SM fit)
    name,s,p=data[0];t=task(s,p,3);ys=np.zeros((3,len(p)));idx=p.index([2,3]);ys[2,idx]=.93
    control={str(k):flow(t,ys,.126,loops=k) for k in (1,2)}
    out=dict(scope='RESEARCH_ONLY_NUMERICAL_NOT_NHC_CERTIFIED',initial_g=[.36,.65,1.16],mu0_GeV=173,end_GeV=1e18,epsilon='1/100',quartic_upper=1,grid=dict(y=[.05,.2,.4,.6,.8,.93],lam=[.03,.126,.25]),records=records,sm_top_only=control,seconds=time.monotonic()-start)
    (ROOT/'rg2_041_flows.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print('flow agreement',sum(r['agreement'] for r in records),len(records), 'time',out['seconds'], 'SM control',control,flush=True)

if __name__=='__main__':main()

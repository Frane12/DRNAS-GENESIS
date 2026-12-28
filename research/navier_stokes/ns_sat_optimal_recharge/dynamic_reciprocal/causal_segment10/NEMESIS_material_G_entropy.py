#!/usr/bin/env python3
"""Read-only material G entropy diagnostic on 45 accepted Fourier samples.
No evolution, no claimed continuum quadrature, no dissipation debit.
"""
import argparse,json,math,pathlib
import numpy as np
from scipy import fft
import NEMESIS_first_doubling_refinement as old
import NEMESIS_dense_Rsharp_second_record_pilot as d
B2_NUM=42633232353520000; B2_DEN=10**12
B=math.sqrt(B2_NUM/B2_DEN); NU=d.NU; Z0=d.Z0
LANEMAP={'N320-primary':'Primary','N320-half':'half','N352-spatial':'spatial'}
def dump(p,x):p.write_text(json.dumps(x,indent=2,sort_keys=True,allow_nan=False))
def calc(g,u,prior):
    dgrid=d.Diagnostic(g);k=dgrid.k;l=dgrid.l;li=dgrid.li;inv=dgrid.inv;fr=dgrid.fr
    a=np.zeros((3,*l.shape),complex);idx=dgrid.idx;a[:,idx[0],idx[1],idx[2]]=g.sparse(u)
    v=inv(a);A=np.stack([inv(1j*kj*a) for kj in k],axis=1)
    G=np.einsum('ij...,j...->i...',A,v,optimize=False);gh=fr(G)
    dot=sum(k[j]*gh[j] for j in range(3));pgh=-np.stack([kj*dot*li for kj in k]);pg=inv(pgh)
    H=G+pg;hh=gh+pgh
    speed=np.sqrt(np.sum(G*G,axis=0));log=np.log1p(speed/B)
    dir=np.divide(G,speed,out=np.zeros_like(G),where=speed>0)
    f=np.divide(log,speed,out=np.full_like(speed,1/B),where=speed>0)
    radial=1/(B+speed);psi=f*G
    Phi=(speed+B)*log-speed
    R1=np.zeros_like(G);R2=-np.einsum('ij...,j...->i...',A,pg,optimize=False);R3=-np.einsum('ij...,j...->i...',A,G,optimize=False)
    R4=np.zeros_like(G);transport=np.zeros_like(G)
    flux=Dr=Da=0.;flux_parts=[0.,0.,0.]
    for j,kj in enumerate(k):
        dg=inv(1j*kj*gh);dpg=inv(1j*kj*pgh)
        gr=np.sum(dir*dg,axis=0);gradpsi=f*dg+(radial-f)*dir*gr
        # At |G|=0 dir=0 and Hessian=I/b; radial rule is continuous.
        Dr+=NU*float(np.mean(radial*gr*gr))
        Da+=NU*float(np.mean(f*(np.sum(dg*dg,axis=0)-gr*gr)))
        T1=pg*v[j];T2=v*H[j];T3=2*NU*np.sum(A*A[j][None,...],axis=1)
        for ii,T in enumerate((T1,T2,T3)):flux_parts[ii]+=float(np.mean(np.sum(gradpsi*T,axis=0)))
        R1-=v[j]*dpg;transport+=v[j]*dg
        for kk in range(j,3):
            coeff=A[j,kk] if kk==j else A[j,kk]+A[kk,j]
            R4-=2*NU*coeff*inv(-kj*k[kk]*a)
    flux=sum(flux_parts)
    inner=lambda x,y:float(np.mean(np.sum(x*y,axis=0)))
    parts=[inner(psi,R) for R in (R1,R2,R3,R4)];R=R1+R2+R3+R4
    ut=-hh-NU*l*a
    nt=np.zeros_like(a);nt[:,idx[0],idx[1],idx[2]]=g.sparse(g.Nforce(u))-NU*g.lf*g.sparse(u)
    def tangent(uth):
        vv=inv(uth);z=np.einsum('ij...,j...->i...',A,vv,optimize=False)
        for j,kj in enumerate(k):z+=v[j]*inv(1j*kj*uth)
        return z
    gdot=tangent(ut);delta=tangent(nt-ut);lap=inv(-l*gh)
    res=gdot+transport-NU*lap-R
    l2=lambda x:math.sqrt(max(0.,inner(x,x)))
    tangent_full=inner(psi,gdot);tangent_corr=inner(psi,delta);target=flux-Dr-Da
    Jrate=flux-Da
    M=float(prior['M']);X=M/Z0;w=float(prior['w']);aa=(1+X**(-.25))**(-1.5)
    gradp2=inner(pg,pg)
    return dict(t=prior['t'],sha=prior['sha'],M=M,X=X,w=w,U=prior['U'],Z=prior['Z'],A=prior['A'],b=B,g2=inner(G,G),gmax=float(speed.max()),Phi=float(Phi.mean()),
                raw_pressure_hessian=parts[0],raw_pressure_accel=parts[1],raw_nonlinear=parts[2],raw_viscous_mixed=parts[3],
                strong_source_sum=sum(parts),flux_pressure_tensor=flux_parts[0],flux_H_tensor=flux_parts[1],flux_visc_tensor=flux_parts[2],flux=flux,radial_D=Dr,angular_D=Da,
                Jrate=Jrate,tangent_full=tangent_full,tangent_native=tangent_full+tangent_corr,native_Galerkin_tangent_correction=tangent_corr,
                entropy_tangent_residual=tangent_full-target,flux_strong_residual=flux-sum(parts),transport_entropy=inner(psi,transport),
                material_residual_l2=l2(res),material_relative_residual=l2(res)/max(1.,l2(R),l2(gdot)+l2(transport)+NU*l2(lap)),native_material_residual_l2=l2(res+delta),
                grad_p2=gradp2,projected_G2=inner(H,H),pressure_orthogonality=inner(H,pg),
                pressure_cost_rate=aa*w*gradp2/M,P_h=prior['P'],D_h=prior['D3h'],S_h=prior['S_h'],record_coefficient=prior['record_coefficient'])
def run(lane,out,priorfile):
    out.mkdir(parents=True,exist_ok=True)
    prior=json.loads(priorfile.read_text())['lanes'][LANEMAP[lane]]
    z,status,summ,hist=d.getzip(lane);g=old.Grid(int(status['N']));rows=[]
    for p in prior:
        state=np.load(__import__('io').BytesIO(z.read(p['file'])))
        assert old.digest(state['u'])==str(state['sha'])==p['sha'];assert np.array_equal(state['k'],g.kflat)
        r=calc(g,g.loadflat(state['u']),p);rows.append(r);dump(out/'material_rows.json',rows)
        print('MATERIAL_ROW',lane,len(rows),r['t'],r['material_relative_residual'],r['Jrate'],flush=True)
    dump(out/'status.json',dict(lane=lane,n=len(rows),scope='read-only periodic native Fourier snapshot diagnostics',complete=len(rows)==len(prior),b=B,b2_exact=[B2_NUM,B2_DEN],archive_sha=d.PINS[lane]))
def summarize(rows,method):
    from scipy.integrate import simpson
    T=np.array([r['t'] for r in rows]);lm=np.log([r['X'] for r in rows]);q=np.trapezoid if method=='trap' else simpson
    def integ(k):return float(q([r[k] for r in rows],x=T))
    J=integ('Jrate');Dr=integ('radial_D');Phi=rows[-1]['Phi']-rows[0]['Phi'];C=integ('pressure_cost_rate')
    denominator=NU**2*(lm[-1]**(1/3)) if lm[-1]>0 else None
    P=float(q([r['w']*r['P_h'] for r in rows],x=T))
    Bm=float((q if np.all(np.diff(lm)>0) else np.trapezoid)([r['record_coefficient'] for r in rows],x=lm))
    R=P-Bm;L=math.log1p(float(lm[-1]));kappa=41.34729061*NU**3
    return dict(n=len(rows),J=J,radial_D=Dr,delta_Phi=Phi,entropy_closure=J-Dr-Phi,
                tangent_full=integ('tangent_full'),native_correction=integ('native_Galerkin_tangent_correction'),angular_D=integ('angular_D'),
                J_normalized=J/denominator if denominator else None,denominator=denominator,Rsharp=R,Rsharp_loglog=R/L if L>0 else None,
                pressure_cost=C,Rnet_provisional=R-2*kappa/(3*NU)*C,
                Rnet_provisional_loglog=(R-2*kappa/(3*NU)*C)/L if L>0 else None,
                pressure_hessian=integ('raw_pressure_hessian'),pressure_accel=integ('raw_pressure_accel'),nonlinear=integ('raw_nonlinear'),visc_mixed=integ('raw_viscous_mixed'))
def match(root,out):
    out.mkdir(parents=True,exist_ok=True);lanes={};missing=[]
    for lane in LANEMAP:
        base=root/('material-'+lane);p=base/'material_rows.json';s=base/'status.json'
        if not p.exists() or not s.exists():missing.append(lane);continue
        status=json.loads(s.read_text());rows=json.loads(p.read_text());assert len(rows)==status['n']==15
        pref=[dict(t=rows[i]['t'],**summarize(rows[:i+1],'trap')) for i in range(1,len(rows))]
        lanes[lane]=dict(status=status,rows=rows,prefix=pref,trap=summarize(rows,'trap'),simpson=summarize(rows,'simpson'),
          max_material_relative_residual=max(x['material_relative_residual'] for x in rows),max_entropy_tangent_residual=max(abs(x['entropy_tangent_residual']) for x in rows),
          max_flux_strong_residual=max(abs(x['flux_strong_residual']) for x in rows))
    comp={}
    if not missing:
        a=lanes['N320-primary']['rows']
        for name in ('N320-half','N352-spatial'):
            b=lanes[name]['rows'];keys=('flux','strong_source_sum','Jrate','tangent_full','Phi','radial_D','angular_D','grad_p2')
            comp[name]={k:max(abs(v[k]-u[k])/max(1.,abs(v[k]),abs(u[k])) for v,u in zip(a,b)) for k in keys}
    result=dict(scope='15 samples per lane; no rigorous time quadrature or continuum certification; no J extrapolation; Rnet provisional kappa unverified',missing=missing,lanes=lanes,comparisons=comp,accepted_dense_Rsharp={'N320-primary':-81.57519644879945,'N320-half':-81.57519644881445,'N352-spatial':-81.5751964357437})
    dump(out/'material_matched.json',result)
    print('MATERIAL_MATCHED',json.dumps({k:v for k,v in result.items() if k!='lanes'}),flush=True)
    for k,v in lanes.items():print('MATERIAL_LANE',k,json.dumps({a:b for a,b in v.items() if a not in ('rows','prefix')}),flush=True)
def main():
    p=argparse.ArgumentParser();p.add_argument('action',choices=['run','match']);p.add_argument('--lane',choices=LANEMAP);p.add_argument('--root',type=pathlib.Path,default=pathlib.Path('inputs'));p.add_argument('--out',type=pathlib.Path,default=pathlib.Path('result'));p.add_argument('--prior',type=pathlib.Path,default=pathlib.Path(__file__).with_name('nemesis_common_pressure_first_record.json'));a=p.parse_args()
    if a.action=='run':run(a.lane,a.out,a.prior)
    else:match(a.root,a.out)
if __name__=='__main__':main()

import json,sys,numpy as np
from scipy.optimize import brentq
def eig(A):return np.linalg.eigvalsh(A)[-1]
def first_neg(ts,z):
    for i in range(len(z)-1):
        if z[i]>0 and z[i+1]<=0:return (float(ts[i]),float(ts[i+1]),float(ts[i]+(ts[i+1]-ts[i])*z[i]/(z[i]-z[i+1])))
    return None
def crossing(f,H=1.5):
    xs=np.linspace(0,H,1501);zs=[f(x) for x in xs]
    for i in range(len(xs)-1):
        if zs[i]>0>=zs[i+1]:return float(brentq(f,xs[i],xs[i+1]))
    return None
def cross_gate(B):
    d=-np.diag(B)
    if np.min(d)<=0:return None
    C=B/np.sqrt(np.outer(d,d))+np.eye(3);a,b,c=C[0,1],C[0,2],C[1,2]
    return dict(c=[float(a),float(b),float(c)],pair=[float(1-y*y) for y in (a,b,c)],det=float(1-a*a-b*b-c*c-2*a*b*c),lambdaC=float(eig(C)),pair_pass=bool(max(abs(a),abs(b),abs(c))<=1))
def analyze(fn):
    d=json.load(open(fn));rr=d['rows'];ts=np.array([r['t'] for r in rr]);M=np.array([r['M'] for r in rr]);D=np.array([r['D'] for r in rr]);J=np.array([r['J'] for r in rr]);B=M-M[0]
    z=np.array([eig(A) for A in D]);diag=np.max(np.diagonal(D,axis1=-2,axis2=-1),axis=1);cum=np.array([eig(A) for A in B])
    def interpolated_cross(As,fun):
        for i in range(len(ts)-1):
            if fun(As[i])>0>=fun(As[i+1]):
                h=brentq(lambda h:fun((1-h)*As[i]+h*As[i+1]),0,1)
                return float(ts[i]+h*(ts[i+1]-ts[i]))
        return None
    pairmax=lambda A:max(eig(A[np.ix_(p,p)]) for p in [(0,1),(0,2),(1,2)])
    out=dict(matrix_rate_cross=interpolated_cross(D,eig),matrix_cum_cross=interpolated_cross(B,eig),pair_rate_cross=interpolated_cross(D,pairmax),N=d['N'],dt=d['dt'],sample=d['sample'],Q=d['Q'],rate_cross=first_neg(ts,z),diag_cross=first_neg(ts,diag),cum_cross=first_neg(ts,cum),max_closure=max(r['closure'] for r in rr),rows={},rate_forecasts=[],cum_forecasts=[],endpoint_checks=[])
    for t0 in [.48,.6,.72,.84,.9,.96,1.08,1.2,1.44,1.56,1.62]:
        i=int(np.argmin(abs(ts-t0)));B0=D[i];vals,vec=np.linalg.eigh(B0);v=vec[:,-1];parts={k:float(v@np.array(X)@v) for k,X in rr[i]['parts'].items()}
        gaps=vals[-1]-vals[:-1];rot=(vec[:,:2].T@J[i]@v)
        rot_term=float(2*np.sum(rot*rot/gaps)) if min(gaps)>1e-12 else None
        angular_speed=float(np.linalg.norm(rot/gaps)) if min(gaps)>1e-12 else None
        out['rows'][str(ts[i])]=dict(rotation_reselection=rot_term,angular_speed=angular_speed,diag=np.diag(B0).tolist(),eig=vals.tolist(),direction=v.tolist(),cum_max=float(cum[i]),acceleration=float(v@J[i]@v),parts=parts,gate=cross_gate(B0))
        if z[i]>0 and .48<=t0<=.96:
            h=crossing(lambda h:eig(B0+h*J[i]),1.2);fixed_h=-z[i]/float(v@J[i]@v) if float(v@J[i]@v)<0 else None
            if h is not None:
                jj=int(np.argmin(abs(ts-(ts[i]+h))));error=np.linalg.norm(D[jj]-(B0+(ts[jj]-ts[i])*J[i]),2)
                out['rate_forecasts'].append(dict(t=float(ts[i]),prediction=float(ts[i]+h),frozen_direction_prediction=None if fixed_h is None else float(ts[i]+fixed_h),replay_nearest=float(ts[jj]),replay_lambda=float(z[jj]),matrix_error=float(error)))
        if cum[i]>0 and .72<=t0<=1.56:
            h=crossing(lambda h:eig(B[i]+h*D[i]+.5*h*h*J[i]),1.5)
            if h is not None:
                jj=int(np.argmin(abs(ts-(ts[i]+h))));dh=ts[jj]-ts[i];error=np.linalg.norm(B[jj]-(B[i]+dh*D[i]+.5*dh*dh*J[i]),2)
                out['cum_forecasts'].append(dict(t=float(ts[i]),prediction=float(ts[i]+h),replay_nearest=float(ts[jj]),replay_lambda=float(cum[jj]),matrix_error=float(error)))
    # Exact time integral identity M(t)-M(0)=int D; Simpson over regular sample grid and local Taylor errors.
    from scipy.integrate import simpson
    out['endpoint_defect']=float(np.max(abs(B[-1]-simpson(D,x=ts,axis=0))))
    for i in range(len(ts)-1):
        h=ts[i+1]-ts[i]
        out['endpoint_checks'].append([float(ts[i]),float(np.linalg.norm(D[i+1]-D[i]-h*J[i],2)),float(np.linalg.norm(M[i+1]-M[i]-h*D[i]-.5*h*h*J[i],2))])
    return out
if __name__=='__main__':
    print(json.dumps([analyze(f) for f in sys.argv[1:]],indent=2))

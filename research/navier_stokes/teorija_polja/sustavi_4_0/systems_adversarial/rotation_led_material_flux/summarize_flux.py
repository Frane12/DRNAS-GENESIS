import json,numpy as np,glob
base=json.load(open('construct_48_.01_.01_10.json'));Q=np.array(base['initial']['rows'][0]['Q']);B=np.array(next(r for r in base['times'] if abs(r['t']-.76)<1e-8)['rows'][0]['Bplane'])
E=Q@np.linalg.eigh(B)[1];E=np.column_stack([E,np.cross(E[:,0],E[:,1])]);V_A=.0005
def norm(a):return float(np.linalg.norm(a,2))
def diag(a):return np.diag(E.T@a@E).tolist()
summary={}
for f in sorted(glob.glob('flux_[0-9]*.json')):
 d=json.load(open(f));va,vb,vc=d['volumes'];vw=d['nested_volume'];allrows=[]
 for r in d['times']:
  a,w=np.array(r['F']['0_10']),np.array(r['F']['1_10']); aa,ww=np.array(r['F']['0_6']),np.array(r['F']['1_6'])
  L=[np.array(z['L']) for z in r['rows']];D=[np.array(z['D']) for z in r['rows']]
  # distinct physical zones with exact cancellation. Independent B volume separately.
  F=[a,w-a,-w]; LL=[L[0],L[1]-L[0],np.array(r['box']['L'])-L[1]]
  DD=[D[0],D[1]-D[0],np.array(r['box']['D'])-D[1]]
  allrows.append(dict(t=r['t'],FA=diag(a/va),FW=diag(w/va),FB=diag((w-a)/va),
                      LA=diag(L[0]/va),DA=diag(D[0]/va),LB=diag(L[2]/va),DB=diag(D[2]/va),
                      flux_cancel=norm(sum(F)),zone_sum=norm(sum(DD)-np.array(r['box']['D'])),
                      grad_sum=norm(sum(LL)-np.array(r['box']['L'])),
                      closure_A=norm((a-L[0]-D[0])/va),closure_W=norm((w-L[1]-D[1])/vw),
                      closure_B_ind=norm((w-a-L[2]-D[2])/vb),
                      B_diff_D=norm((D[1]-D[0]-D[2])/vb),B_diff_L=norm((L[1]-L[0]-L[2])/vb),
                      face_A_quadrature=norm((a-aa)/va),face_W_quadrature=norm((w-ww)/vw),
                      det_error=r['det_error'],cofactor_error=r['cofactor_error'],
                      box_visc_closure=r['box']['visc_closure'],
                      replay_G_error=r.get('replay_G_error',None),replay_D_error=r.get('replay_D_error',None)))
 t=np.array([r['t'] for r in allrows]);g={}
 for key in ['FA','FW','FB','LA','DA','LB','DB']:
  x=np.array([r[key] for r in allrows])
  cross=[[(float(t[j]),float(t[j+1])) for j in np.where(x[:-1,i]*x[1:,i]<0)[0]] for i in range(3)]
  g[key]={'integral':np.trapezoid(x,t,axis=0).tolist(),'gross_positive':np.trapezoid(np.maximum(x,0),t,axis=0).tolist(),'gross_negative':np.trapezoid(np.minimum(x,0),t,axis=0).tolist(),'sign_crossings':cross,'min':x.min(axis=0).tolist(),'max':x.max(axis=0).tolist()}
 mx={k:max((r[k] for r in allrows if r[k] is not None),default=None) for k in allrows[0] if k not in ['t','FA','FW','FB','LA','DA','LB','DB']}
 summary[f]=dict(N=d['N'],dt=d['dt'],power=d['power'],end=t[-1],integrals=g,max=mx,points={str(ti):allrows[int(np.argmin(abs(t-ti)))] for ti in [0,.2,.4,.56,.58,.74,.76,.86,.88,1.1] if ti<=t[-1]+1e-8},rows=allrows)
json.dump(dict(E=E.tolist(),files=summary),open('flux_summary.json','w'),indent=2)
for f,a in summary.items():
 r=a['points'].get('0.76');print(f,a['end'],'FA cross',a['integrals']['FA']['sign_crossings'],'FW cross',a['integrals']['FW']['sign_crossings'],'max',a['max'])
 if r:print(' .76',r)

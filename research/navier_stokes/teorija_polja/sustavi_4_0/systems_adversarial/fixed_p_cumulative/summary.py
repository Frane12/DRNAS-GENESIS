import os,sys,json,numpy as np
from scipy.integrate import simpson,cumulative_simpson
def summarize(path):
 out={}
 for N in (48,80):
  d=json.load(open(os.path.join(path,f'p4_{N}.json')));r=d['rows'];p=json.load(open(os.path.join(path,f'pcap{N}final.json')))['rows'];t=np.array([a['t'] for a in r]);B=np.array([a['B'] for a in r]);arr=lambda k:np.array([a[k] for a in r]);a=lambda k:np.array([x[k] for x in p]);integ=lambda x:float(simpson(x,x=t))
  assert len(r)==len(p) and max(abs(t-a('t')))<1e-12
  q=1.6;s=cumulative_simpson(B,x=t,initial=0)
  P=np.array([integ(a('P4')/B),integ(a('P4dev')/B)]);G=np.array([[integ(a('f4norm')*B**(-2.5)),integ(a('f4cross')*B**(-2.5))],[integ(a('f4cross')*B**(-2.5)),integ(a('f4devnorm')*B**(-2.5))]])
  cred=integ(a('credit')*B**.5);pn=integ(a('pnorm')*B**.5); C=2*integ(a('Cnorm')*B**.5); plane=integ(a('plane')*B**.5);zero=integ(a('zero')*B**.5);proj=float(P@np.linalg.pinv(G)@P)
  gsq=integ((1+s)*arr('g')**2*B);fw=integ((1+s)*arr('Fnorm')*B)
  out[str(N)]=dict(nodes=len(r),end_t=float(t[-1]),Z_ratio=r[-1]['Z']/r[0]['Z'],B_ratio=float(B[-1]/B[0]),clock=integ(B),g_initial=r[0]['g'],g_final=r[-1]['g'],g_min=float(min(arr('g'))),g_min_t=float(t[np.argmin(arr('g'))]),
   logB_res=q*integ(arr('mu'))-float(np.log(B[-1]/B[0])),g_clock_res=integ(arr('g_clock_deriv')*B)-(r[-1]['g']-r[0]['g']),
   max_mean_res=float(max(abs(arr('mu_res')))),max_second_res=float(max(abs(arr('second_res')))),max_source_res=float(max(abs(arr('physical_source_res')))),max_vec_abs=float(max(arr('closure2'))),
   physical={k:integ(arr(k)/B) for k in ['material_accel','variance','acceleration','traceS','traceW','traceDev','trace_min']},
   physical_sources={k:integ(np.array([x['sources'][k] for x in r])/B) for k in r[0]['sources']},trace_ratio=[float(min(arr('trace_ratio'))),float(max(arr('trace_ratio')))],
   pressure=dict(P=P.tolist(),G=G.tolist(),eig=np.linalg.eigvalsh(G).tolist(),credit=cred,pnorm=pn,twiceC=C,plane=plane,zero=zero,projection=proj,shared_pressure_residual=pn-proj,cap_full=float(np.sqrt(G[0,0]*pn)),cap_dev=float(np.sqrt(G[1,1]*pn)),cap_ratio=float(np.sqrt(pn/cred)),used_fraction=proj/pn,budget_res=cred-pn-C-plane-zero,full_pair_res=float(max(abs(a('P4')-np.array([x['sources']['pressure_near']+x['sources']['pressure_far'] for x in r])))),dev_pair_res=float(max(abs(a('P4dev')-arr('traceDev'))))),
   variance=dict(terms={k:integ(a(k)/B) for k in ['V','V_K','cross_K','curvature']},max_V_res=float(max(abs(a('V')-arr('variance')))),max_mean_b=float(max(abs(a('mean_b')))),max_split_res=float(max(abs(a('variance_split_res')))),cross_range=[float(min(a('cross_K'))),float(max(a('cross_K')))]),
   action=dict(weighted_gsquare=gsq,weighted_F=fw,closure=fw-((1+s[-1])*arr('g')[-1]-arr('g')[0])-q*gsq+integ(arr('g')*B)))
 return out
if __name__=='__main__':print(json.dumps(summarize(sys.argv[1]),indent=2))

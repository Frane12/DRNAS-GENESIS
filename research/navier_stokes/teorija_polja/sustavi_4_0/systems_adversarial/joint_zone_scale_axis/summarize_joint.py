import json,numpy as np,glob
from scipy.integrate import simpson
results={}
def tr(a):return np.trace(a,axis1=-2,axis2=-1)
def arr(r,k):return np.array([x[k] for x in r])
def norms(a):return float(np.max(abs(a)))
for f in sorted(glob.glob('joint_[0-9]*.json')):
 d=json.load(open(f));r=d['rows'];idx=[0]+[j for j,x in enumerate(r) if x['event']];out=dict(N=d['N'],dt=d['dt'],n=len(r),end=r[-1]['t'],records=[r[i]['t'] for i in idx],max={k:max(x[k] for x in r) for k in ['G_cross_closure','B_cross_closure','B_split_closure','TG_antisym','TK_antisym','Gglobal_closure','Kglobal_closure']},intervals=[])
 # Compare exact same saved states and material marks from original chronological K5 archive.
 oldf={32:'k32.json',48:'k48half.json',64:'k64.json'}[d['N']];old=json.load(open(oldf))['rows'];matches=[]
 for x,y in zip(r,old):
  if abs(x['t']-y['t'])<1e-8:
   matches.append([abs(x['Z']-y['Z']),norms(np.array(x['local_full_G'])-np.array(y['particle_G'])),norms(np.array(x['local_full_B'])-np.array(y['particle_B']))])
 out['replay']=dict(matches=len(matches),max=np.max(matches,axis=0).tolist() if matches else None)
 E=np.linalg.eigh(np.array(r[0]['Gglobal']).sum(axis=0))[1]
 for a,b in zip(idx[:-1],idx[1:]):
  rr=r[a:b+1];t=arr(rr,'t');A,B=rr[0],rr[-1]
  integ=lambda key:simpson(arr(rr,key),x=t,axis=0)
  trap=lambda key:np.trapezoid(arr(rr,key),x=t,axis=0)
  dG=np.array(B['Gbc'])-np.array(A['Gbc']);dK=np.array(B['Kbc'])-np.array(A['Kbc']);GG=np.array(B['Gglobal'])-np.array(A['Gglobal']);KG=np.array(B['Kglobal'])-np.array(A['Kglobal'])
  TG,TK,SG,PK,DG,DK=map(integ,['TG','TK','SG','PK','DG','DK']);IG=integ('Bbc');IK=integ('Kpbc')
  SGC=TG.sum(axis=1)+SG+DG;KGC=TK.sum(axis=1)+PK+DK
  def shares(R):
   A=np.array(R['Gbc']);g=np.stack([A[:,i,i] for i in range(4)],axis=1)
   p=np.einsum('ij,rbik,kj->rbj',E,g,E);assert p.min()>-1e-10
   p=np.maximum(p,0);return p/p.sum()
  p0=shares(A);p1=shares(B);dist=float(np.sum((np.sqrt(p1)-np.sqrt(p0))**2));price=dist/(t[-1]-t[0])
  sectorG=np.array([q['G'] for q in B['sectors']])-np.array([q['G'] for q in A['sectors']])
  sectorK=np.array([q['K'] for q in B['sectors']])-np.array([q['K'] for q in A['sectors']])
  sG=np.array(B['sector_local']['G'])-np.array(A['sector_local']['G']);sK=np.array(B['sector_local']['K'])-np.array(A['sector_local']['K'])
  out['intervals'].append(dict(t=[t[0],t[-1]],Z=[A['Z'],B['Z']],local_dZ=tr(dG.sum(axis=(1,2))).tolist(),
     local_Z_fineonly=tr(dG[:,2:,2:].sum(axis=(1,2))).tolist(),local_Z_lowonly=tr(dG[:,:2,:2].sum(axis=(1,2))).tolist(),local_Z_cross=tr(2*dG[:,2:,:2].sum(axis=(1,2))).tolist(),
     local_G_diagband=tr(np.stack([dG[:,i,i] for i in range(4)],axis=1)).tolist(),
     local_G_rowband=tr(dG.sum(axis=2)).tolist(),local_K_diagband=tr(np.stack([dK[:,i,i] for i in range(4)],axis=1)).tolist(),
     local_K_rowband=tr(dK.sum(axis=2)).tolist(),global_dZ_band=tr(GG).tolist(),global_dE_band=tr(KG).tolist(),
     local_quad_delta_trace=float(np.trace(np.array(B['local_quad_residual'])-np.array(A['local_quad_residual']))),
     local_quad_delta_op=float(np.linalg.norm(np.array(B['local_quad_residual'])-np.array(A['local_quad_residual']),2)),
     TG=tr(TG).tolist(),TK=tr(TK).tolist(),SG=tr(SG).tolist(),PK=tr(PK).tolist(),DG=tr(DG).tolist(),DK=tr(DK).tolist(),
     global_G_resid=tr(GG-SGC).tolist(),global_K_resid=tr(KG-KGC).tolist(),global_G_resid_op=norms(GG-SGC),global_K_resid_op=norms(KG-KGC),
     global_TG_trap_diff=norms(TG-trap('TG')),global_TK_trap_diff=norms(TK-trap('TK')),
     local_G_time_resid=tr(dG-IG).sum(axis=(1,2)).tolist(),local_G_pair_resid_op=norms(dG-IG),local_K_pair_resid_op=norms(dK-IK),
     local_split=[tr(integ(key)).sum(axis=(1,2)).tolist() for key in ['BGs','BGc','BGv','BGr']],
     Hellinger2=dist,share_path_price_lower=price,shares_begin=p0.tolist(),shares_end=p1.tolist(),
     global_sector_dZ=tr(sectorG).tolist(),global_sector_dE=tr(sectorK).tolist(),global_sector_sum_error=norms(sectorG.sum(axis=0)-GG.sum(axis=0)),local_sector_G_match=norms(sG.sum(axis=(1,2))-dG.sum(axis=(1,2))),local_sector_K_match=norms(sK.sum(axis=(1,2))-dK.sum(axis=(1,2)))))
 results[f]=out
json.dump(results,open('joint_summary.json','w'),indent=2)
for f,a in results.items():
 print(f,a['records'],'replay',a['replay'],'max',a['max'])
 for i in a['intervals']:
  print('interval',i['t'],'Z',i['local_dZ'],'fine',i['local_Z_fineonly'],'mixed',i['local_Z_cross'],'global',i['global_dZ_band'],'price',i['share_path_price_lower'],'Qdelta',i['local_quad_delta_trace'])
  print('TG',np.round(i['TG'],5),'TK',np.round(i['TK'],6),'SG',np.round(i['SG'],5),'DG',np.round(i['DG'],5),'res',i['global_G_resid'],'localres',i['local_G_time_resid'])

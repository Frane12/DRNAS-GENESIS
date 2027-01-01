"""Independent exact audit of released plane patch <-> published layer charges.
Does not recompute the admissible physical charges in exterior/stage."""
import json,hashlib,collections
import numpy as np
from fractions import Fraction as Q
from pathlib import Path
root=Path('/tmp/ab2/raw/count');p=root/'plane_credit.npz';rows_path=root/'plane_credit_rows.json';assert hashlib.sha256(p.read_bytes()).hexdigest()=='83f7e2cd91caf58eb2686d658aad069bdba8722b28ce7720f02873a3f7995955' and hashlib.sha256(rows_path.read_bytes()).hexdigest()=='49c646f58bdeccdf1041e81be2ae6713f78176d64fb8266bf07a7a89df70a88c'
C=json.loads((root/'cells.json').read_text());ids={tuple(x['id']):x for x in C['cells']};box={k:tuple(Q(float.fromhex(v))for v in c['box'])for k,c in ids.items()};H0=Q(float.fromhex(C['H0']));grid=H0/2**C['Lmax'];R=json.loads(rows_path.read_text());assert R['pass'] and not R['dummy'] and R['ls']==78;L=collections.defaultdict(list);f=lambda x:Q(float.fromhex(x))if type(x)==str else Q(x)
for r in R['rows']:
 k=tuple(r[0]);assert k in box and len(r)==6;L[k,r[1],r[2]].append(tuple(f(x)for x in r[3:]))
for (k,n,l),v in L.items():
 v.sort();assert v[0][0]==box[k][2] and v[-1][1]==box[k][3] and all(a<b and y>=0 for a,b,y in v) and all(v[i][1]==v[i+1][0]for i in range(len(v)-1))
z=np.load(p,allow_pickle=False);spec=json.loads(str(z['spec']));use={};records=[]
for i,t in enumerate(spec):
 n,l=t['n'],t['l'];r1,r2,d=map(Q,t['box']);assert n<0 and 1<=l<=78<l-n and 0<d<=H0
 ks=sorted((K for K,c in box.items()if c[2]==0 and r1<=c[0] and c[1]<=r2),key=lambda K:box[K][0]);assert ks and box[ks[0]][0]==r1>0 and box[ks[-1]][1]==r2 and all(box[a][1]==box[b][0]for a,b in zip(ks,ks[1:])) and all(abs(n)<=ids[K]['J']for K in ks)
 assert len(ks)==len(t['b']);bb=[[tuple(Q(y)for y in e)for e in v]if isinstance(v,list)else[(Q(0),d,Q(v))]for v in t['b']];assert all(x[0][0]==0 and x[-1][1]==d and all(a<b and y>0 for a,b,y in x) and all(x[j][1]==x[j+1][0]for j in range(len(x)-1))for x in bb)
 assert z[f'seg_{i}'].tolist()==[[int(box[K][0]/grid),int(box[K][1]/grid)]for K in ks]
 covered=sum(max(0,min(c[1],r2)-max(c[0],r1))*max(0,min(c[3],d)-c[2])for c in box.values());assert covered==(r2-r1)*d
 hit=0
 for K,c in box.items():
  w=[b for b,a in zip(bb,ks)if c[2]<d and c[0]<box[a][1] and box[a][0]<c[1]]
  if not w:continue
  for j,(z1,z2,y)in enumerate(L.get((K,n,l),[(c[2],c[3],Q(0))])):
   key=(K,n,l,j);met=[e[2]for x in w for e in x if e[0]<z2 and z1<e[1]];x=max(met+[Q(0)]);use[key]=(use.get(key,(Q(0),))[0]+x,y);hit+=int(x>0)
 records.append({'patch':i,'n':n,'l':l,'segments':len(ks),'charged_layer_overlaps':hit})
bad=[(k,str(x),str(y))for k,(x,y)in use.items()if x>y];active=[(k,x,y)for k,(x,y)in use.items()if x>0 and y>0];maxratio=max((x/y for k,x,y in active),default=Q(0));margin=min((y-x for k,x,y in active),default=Q(0));out={'released_rows':len(R['rows']),'row_groups':len(L),'patches':records,'active_layer_charges':len(active),'over_budget_count':len(bad),'over_budget_examples':bad[:4],'largest_utilization_exact':str(maxratio),'largest_utilization':float(maxratio),'minimum_margin_exact':str(margin),'minimum_margin':float(margin),'status':'exact released spec vs published row budgets and geometric cover; does not recompute physical admissibility or final plane table'};Path('/tmp/ab2/plane_charge_audit.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))

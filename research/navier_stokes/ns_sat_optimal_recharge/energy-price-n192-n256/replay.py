import json, math, sys
rs=json.load(open(sys.argv[1]));nu=.00265
assert len(rs)==41 and all(r['t']>p['t'] for p,r in zip(rs,rs[1:]))
for i,r in enumerate(rs):
 k=r['H']-nu*r['Z']**2/(2*r['E']);r['K']=k;r['EZ']=r['E']*r['Z']
 r['Jrate']=max(r['H'],0)**2/r['Z']**3;r['Jprate']=max(k,0)**2/r['Z']**3
 for j,jr in [('J','Jrate'),('Jp','Jprate')]:
  r[j]=0 if not i else rs[i-1][j]+(r[jr]+rs[i-1][jr])*(r['t']-rs[i-1]['t'])/2
def win(a,b,key,j):
 dlog=math.log(b[key]/a[key]);c=a['E']-b['E'];A=b[j]-a[j];rhs=nu*dlog*dlog/4
 return dict(key=key,start_t=a['t'],end_t=b['t'],factor=b[key]/a[key],log_ratio=dlog,c=c,action=A,c_times_action=c*A,required_product=rhs,ratio=c*A/rhs)
for key,j in [('Z','J'),('EZ','Jp')]:
 n=next(i for i,r in enumerate(rs) if r[key]>=2*rs[0][key])
 for a,b in [(rs[0],rs[n]),(rs[n],rs[-1]),(next(r for r in rs if r['t']==2.8),rs[-1]),(rs[0],rs[-1])]:
  print(json.dumps(win(a,b,key,j)))

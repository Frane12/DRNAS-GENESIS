from gnd10 import run,Q
cases=[(Q(1,20),Q(1,20),Q(1,20),4,1),(Q(1,50),Q(1,20),Q(1,40),8,1),(Q(1,20),Q(1,20),Q(1,40),8,1),(Q(1,50),Q(1,5),Q(1,20),4,1),(Q(1,20),Q(1,20),Q(1,40),8,2)]
expected=list(map(Q,['5521032643/500000000000000','5823158361/250000000000000','1225795861/125000000000000','666102695403454922883335052887/500000000000000','3557124917/125000000000000']))
for i,c in enumerate(cases,1):
 r=run(*c); assert r['pass_all']==(i!=4)
 assert Q(r['rows'][-1]['X_exact'])==expected[i-1]
 if i!=4:
  assert all(Q(x['margin_exact'])>0 for x in r['rows'])
  assert Q(r['integrated_error_X1_exact']) < Q(6,1000)
  assert Q(r['integrated_material_vorticity_exact']) < Q(6,1000)
 else:assert r['integrated_error_X1_exact'] is None
 print(i,r['pass_all'],r['rows'][-1]['X_exact'])

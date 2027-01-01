"""Independent exact budget reconstruction from pinned raw metadata; no author code.
Does not certify the underlying quadrature/error estimates or PSD elimination."""
import json,sys,struct,hashlib,math
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
p=Path(sys.argv[1] if len(sys.argv)>1 else '/tmp/abmeta/count')
manifest=dict((n,h) for h,n in (s.split('  ',1) for s in Path('/tmp/ab_manifest').read_text().splitlines()))
for n in ('cells.json','errors.json','errors_folded.npz','block_options.json','final_parameters.json'):
 assert hashlib.sha256((p/n).read_bytes()).hexdigest()==manifest['count/'+n],n
J=lambda n:json.loads((p/n).read_text()); E=J('errors.json'); C={','.join(map(str,c['id'])):c for c in J('cells.json')['cells']}; O=J('block_options.json')['blocks'][0]['options']; P=J('final_parameters.json')['par'];
assert set(C)==set(E['cells']); pi=Q(314159265358979,10**14)
f=lambda x:Q(float.fromhex(x)) if isinstance(x,str) and ('0x' in x) else Q(x)
f32=lambda x:Q(struct.unpack('f',struct.pack('f',float(x)))[0]);
B=Z=0;B2=Z2=0
for k,e in E['cells'].items():
 assert not e.get('pX')
 eb,ex,xd=(f(e.get(n,0)) for n in ('eb','eX','xD')); assert min(eb,ex,xd)>=0
 tau=f(C[k]['taufac']);assert 0<tau<=1
 B+=f32(5*200*tau)*eb; B2+=f32(5*400*tau)*eb
 Z+=ex/f32(.004)+xd/f32(.01)
# The code uses nominal row table max 200 for charges; evaluate larger 400
# separately as an explicit sensitivity experiment, not an asserted requirement.
cf=Q(O['c']);ct=Q(P['c']);mu=Q(P['mu']); t=Q(P['t']);a=cf*mu**2/(4*pi)+B+Z/4;b=1/(4*pi*t)
def split(x):
 hi=float(x); lo=float(x-Q(hi));
 if Q(hi)+Q(lo)>x:lo=math.nextafter(lo,-math.inf)
 return Q(hi)+Q(lo)
sa,sb=split(-a),split(-b);assert sa<=-a and sb<=-b
z=np.load(p/'errors_folded.npz',allow_pickle=False);H=z['harmonics'];F=z['folded']; assert F.shape==(len(C),len(H));pairs=[tuple(map(int,h)) for h in H];idx={h:i for i,h in enumerate(pairs)};assert len(idx)==len(H); neg=[idx[(-h[0],-h[1])] for h in pairs];assert np.array_equal(F,F[:,neg]);assert not any(e.get('cls') for e in E['cells'].values())
report={'cells':len(C),'fold_shape':list(F.shape),'fold_count':int(F.sum()),'fold_negation_exact':True,'c_form':str(cf),'c_target':str(ct),'c_gap':str(cf-ct),'B_nominal':float(B),'B_sensitivity_400':float(B2),'Z':float(Z),'a':float(a),'b':float(b),'a_exact':str(a),'b_exact':str(b),'a_split_rounding_slack':float(-a-sa),'b_split_rounding_slack':float(-b-sb),'target_margin_if_charges_valid':float((cf-ct)*mu**2/(4*pi)),'pX_count':0,'status':'exact budget arithmetic only; underlying B.34 bounds, global matrix/PSD and continuum coercivity unverified'}
print(json.dumps(report,indent=2));Path('/tmp/abdeliver/ab_coercive_budget.json').write_text(json.dumps(report,indent=2))

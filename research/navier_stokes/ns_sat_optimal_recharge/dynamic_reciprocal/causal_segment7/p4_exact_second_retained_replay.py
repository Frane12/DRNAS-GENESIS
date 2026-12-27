#!/usr/bin/env python3
"""Replay actual historical retained heat-tail second center, not a pure Taylor approximation."""
import json,sys,hashlib,time
from fractions import Fraction as F
import original_axial_gmp_streamed_moment_resume_h1 as S
import original_axial_highorder_h1_exact as O
from original_axial_adaptive_h1_recenter import hash_map
sys.set_int_max_str_digits(0)
def digest(x):return hashlib.sha256(json.dumps(x,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def dec(x):
 if isinstance(x,dict):
  if set(x)=={'exact','preview'}:return F(x['exact'])
  return {k:dec(v) for k,v in x.items()}
 if isinstance(x,list):return [dec(v) for v in x]
 return x
def enc(x):
 if isinstance(x,F):return {'exact':str(x),'preview':float(x)}
 if isinstance(x,dict):return {k:enc(v) for k,v in x.items()}
 if isinstance(x,(list,tuple)):return [enc(v) for v in x]
 return x
def export(A):
 d,m=A
 return dict(denominator=d,coefficients=[[k,v] for k,v in sorted(m.items())],hash=hash_map(A),count=len(m),
  max_component=max((max(map(abs,k)) for k in m),default=0),max_k2=max((O.k2(k) for k in m),default=0))
ck=json.load(open(sys.argv[1]));payload=ck.pop('payload_sha256');assert digest(ck)==payload
chain=json.load(open(sys.argv[2]));dyn=json.load(open(sys.argv[3]));qfull=json.load(open(sys.argv[4]));gate=json.load(open(sys.argv[5]))
assert chain['checkpoint_payload']==payload==dyn['checkpoint_payload']==qfull['checkpoint_payload']==gate['checkpoint_payload']
assert chain['terminal_hash']==dyn['chain_terminal']==qfull['chain_terminal']==gate['chain_terminal']
seg=dec(ck['accepted_state'])['segments'][1];d=seg['data']
assert seg['start']==F(1,100) and seg['end']==F(1,50) and seg['steps']==100 and d['mode']=='retained_heat_tail'
assert seg['center_input_hash']==gate['center_hash']
assert F(gate['carried_E']['exact'])==seg['initialE'] and F(gate['carried_X']['exact'])==seg['initialX']
U=(int(gate['center_denominator']),{tuple(k):tuple(v) for k,v in gate['coefficients']})
O.verify(U);assert hash_map(U)==seg['center_input_hash'] and len(U[1])==1228
assert d['coeff_counts']==[1228,1296,1296,1296,1296] and not d['force_tail']
# Same exact segmented convolution backend and bounds as accepted original run.
S.seg.packed.packed_raw=S.seg.segmented
S.durable.packed_raw=S.seg.segmented
S.durable.whole_raw=S.seg.whole_guarded
S.seg.deadline=time.monotonic()+1200
coeff,data=S.streamed_retained_build(4,U,d['threshold'],32<<20,int(d['enrichment_modes']),d['force_tail'],with_moments=True)
# All generated mathematical fields, including residual hashes and moment metadata.
keys=[k for k in data if k not in ('backend','packed_meta')]
# Legacy second segment may predate storing the moment-polynomial metadata.
# Do NOT discard an existing mismatch: compare every present field; absent
# newly generated fields must be exactly the independently checked new moments.
new_keys=[k for k in keys if k not in d]
allowed_new={'center_moment_polynomials','center_coefficient_supports','center_moment_tail_remainder_coeff','center_moment_convention','center_tail_top_derivative_l1mom'}
assert set(new_keys)<=allowed_new,('missing_original_math_field',new_keys)
for key in keys:
 if key in d:assert data[key]==d[key],('retained_replay_mismatch',key)
derived=S.verify_moment_metadata(coeff,data)
assert all(derived[k]==data[k] for k in derived)
S.log('SECOND_NEW_MOMENT_METADATA_EXACT_NOT_HISTORICALLY_STORED',new_keys)
keys=[k for k in keys if k in d]
S.log('SECOND_RETAINED_MATH_FIELDS_EXACT_PASS',keys)
S.log('SECOND_RETAINED_RESIDUAL_HASHES_EXACT_PASS',d['residual_hashes'])
# Recover actual tail after identical N0 ranking, export the non-polynomial heat part.
C,T,corekeys=S.durable.split(U,d['threshold'])
N0=O.projection(S.durable.packed_raw(U,U,diagonal=True,max_bytes=32<<20))
ranked=[]
for k,v in N0[1].items():
 nk=tuple(-x for x in k)
 if k>nk or k in corekeys or nk in corekeys:continue
 ranked.append((-O.k2(k)*sum(x*x for x in v),k,nk))
ranked.sort();added=set()
for score,k,nk in ranked:
 if len(added|{k,nk})>int(d['enrichment_modes']):break
 added|={k,nk}
corekeys|=added
C=S.durable.cutkeys(U,corekeys);T=S.durable.cutkeys(U,set(U[1])-corekeys)
assert hash_map(C)==d['core_hash'] and hash_map(T)==d['tail_hash']
core=[S.durable.cutkeys(v,corekeys) for v in coeff]
for j,v in enumerate(coeff):
 tail=S.durable.cutkeys(v,set(T[1]))
 expected=O.scale(T,F(1))
 for i in range(1,j+1):expected=O.scale(O.diffusion(expected),F(1,i))
 assert S.durable.equal(tail,expected)
 assert S.durable.equal(v,O.coeffsum([(*core[j],F(1)),(*tail,F(1))]))
 # unforced tail: every power is exactly Taylor of heat factor; actual center uses exp.
rows=[]
for i in range(100,200):
 a,b,c=chain['rows'][i],dyn['rows'][i],qfull['rows'][i]
 assert a['row_hash']==b['dependency']==c['dependency'] and a['segment']==1
 assert F(a['start'])==F(i,10000) and F(a['end'])==F(i+1,10000)
 rows.append(dict(index=i,start=a['start'],end=a['end'],dependency=a['row_hash'],poly_radii=b['poly_radii'],dynamic=b,record=c))
out=dict(scope='Original retained heat-tail center exact replay on same accepted second segment. Actual center = sum(core_j*tau^j)+exp(-nu|k|^2*tau)tail0. Full polynomial is diagnostic approximation only; historical poly_radii already include retained heat-tail remainder. No reset. Numerical pressure evaluation of this center is not true continuum integral without actual propagated errors.',checkpoint_payload=payload,chain_terminal=chain['terminal_hash'],original_center_hash=hash_map(U),start=seg['start'],end=seg['end'],initialE=seg['initialE'],initialX=seg['initialX'],matched_metadata_keys=keys,newly_derived_metadata_keys=new_keys,metadata=data,full_poly=[export(x) for x in coeff],core=[export(x) for x in core],tail0=export(T),rows=rows)
with open(sys.argv[6],'w') as f:json.dump(enc(out),f,sort_keys=True)
S.log('P4_SECOND_RETAINED_REPLAY_EXACT_SUMMARY',dict(start=seg['start'],end=seg['end'],initialE=seg['initialE'],initialX=seg['initialX'],full=[{k:v for k,v in export(x).items() if k!='coefficients' and k!='denominator'} for x in coeff],core=[{k:v for k,v in export(x).items() if k!='coefficients' and k!='denominator'} for x in core],tail={k:v for k,v in export(T).items() if k!='coefficients' and k!='denominator'},matched=keys,newly_derived=new_keys))

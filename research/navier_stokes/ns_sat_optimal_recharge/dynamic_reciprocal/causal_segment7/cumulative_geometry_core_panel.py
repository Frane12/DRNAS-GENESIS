import csv,json,pathlib,subprocess,sys,argparse,hashlib,itertools as it
from fractions import Fraction as F
from soft_speed_excess_core_panel import metrics,radial
def smoment(powers):
 # E(product_i n_i^(2p_i)) on S². all nonnegative integer powers
 def odd(k):
  q=1
  for i in range(1,2*k,2):q*=i
  return q
 z=1
 for p in powers:z*=odd(p)
 return F(z,odd(sum(powers)+1))
def prodmom(*diag):
 # E product of diagonal quadratic forms
 return sum(smoment([choice.count(i) for i in range(3)])*product(a[i] for a,i in zip(diag,choice)) for choice in it.product(range(3),repeat=len(diag)))
def product(v):
 z=F(1)
 for x in v:z*=x
 return z
def angular(rowid,r,which):
 b,c,e,f=r['abc']; W=F(r['W'])
 a=tuple(map(F,(-b-e,b,e) if which=='U' else (c+f,-c,-f)))
 speed=F(r['R'] if which=='U' else r['S'])
 m,mp,_=radial(speed,W,'ex'); dh=(m+speed*mp,m,m)
 assert sum(a)==0
 B=tuple(ai*ai*di for ai,di in zip(a,dh))
 R=tuple(ai*di for ai,di in zip(a,dh));A2=tuple(ai*ai for ai in a)
 T=sum(ai*bi for ai,bi in zip(a,B));norm=max(map(abs,a))
 Jmean=sum(B)/3; qmean=sum(a)/3
 moment=prodmom(a,B);assert moment==F(2,15)*T
 k=F(1,4)
 raw=3*(1-k)*moment+3*prodmom(R,A2)-15*prodmom(R,a,a)
 formula=-F(3,35)*sum(R)*sum(A2)-F(31,70)*T
 assert raw==formula
 bound=F(2,5)*norm; ratio=moment/Jmean if Jmean else F(0)
 assert abs(ratio)<=bound
 adverse=r['rank3'] and r['compression'] and r['both_above_cap'] and r['both_speeds_decline'] and r['ex_material_grows']
 return dict(id=rowid,endpoint=which,abc=r['abc'],nu=r['nu'],W=r['W'],speed=str(speed),A=list(map(str,a)),D=list(map(str,dh)),trace=str(sum(a)),qmean=str(qmean),Jmean=str(Jmean),T=str(T),moment=str(moment),raw_geometry=str(raw),ratio=str(ratio),bound=str(bound),rank3=r['rank3'],high=speed>W,prior41=adverse)
def cycles():
 rows=[]
 for b,W,c,e in it.product(map(F,(4,5)),map(F,(1,2)),map(F,(1,2,3)),map(F,(1,2,3))):
  h=lambda r:r**3/(r+W)
  JC=(h(b)-h(b-c))*c;JE=(h(b+e)-h(b))*e
  signed=F(7,8)*(JC-JE)
  jumps=-JC/8-(JE-JC)+JE/8
  assert jumps==signed
  assert (JC==JE)==(signed==0)
  rows.append(dict(b=str(b),W=str(W),compression_speed=str(c),expansion_speed=str(e),rcomp=str(b-c),rexp=str(b+e),Jcomp=str(JC),Jexp=str(JE),signed=str(signed),jumps=str(jumps),both_above_cap=b-c>W,closed_pair=True,volume_preserved=True))
 return rows
def audit(out,tag,rows,queries):
 CORE=pathlib.Path('runtime/core/run.py');assert CORE.is_file()
 n=len(rows);bits=(n-1).bit_length();N=n+bits
 domain=[tuple(range(1,n+1))]
 for i in range(1,n+1):domain.extend((-i,(n+j+1)*(1 if ((i-1)>>j)&1 else -1)) for j in range(bits))
 for name,p in queries.items():
  g=[r for r in rows if p(r)];print('QUERY',json.dumps({'panel':tag,'query':name,'qualifying':len(g),'total':n,'first':g[0] if g else None}),flush=True)
  if not out:continue
  good=[i+1 for i,r in enumerate(rows) if p(r)]
  clauses=domain+[(-i,) for i in range(1,n+1) if i not in good]
  # prove original row-selector semantics by auditing all valid one-hot rows; binary index ensures no 2-row models.
  for i in range(1,n+1):
   vals={i}|{-j for j in range(1,n+1) if j!=i}|{(n+j+1)*(1 if ((i-1)>>j)&1 else -1) for j in range(bits)}
   assert all(any(v in vals for v in c) for c in clauses)==(i in good)
  cnf=out/(tag+'_'+name+'.cnf');cert=out/(tag+'_'+name+'.cert')
  cnf.write_text(f'p cnf {N} {len(clauses)}\n'+''.join(' '.join(map(str,c))+' 0\n' for c in clauses))
  result=subprocess.run([sys.executable,str(CORE),str(cnf),str(cert),'--seconds','15','--audit-seconds','20','--mode','default'],text=True,capture_output=True,timeout=50)
  (out/(tag+'_'+name+'.core.json')).write_text(result.stdout);(out/(tag+'_'+name+'.stderr')).write_text(result.stderr)
  ans=json.loads(result.stdout);assert result.returncode==0 and ans['status']==('SAT' if good else 'UNSAT'),(name,result.stdout,result.stderr)
  info={'panel':tag,'query':name,'qualifying':len(good),'status':ans['status'],'native':ans,'cnf_sha256':hashlib.sha256(cnf.read_bytes()).hexdigest(),'certificate_sha256':hashlib.sha256(cert.read_bytes()).hexdigest()}
  if good:
   ss=cert.read_text().split();assert ss[0]=='v';vals={int(s) for s in ss[1:] if int(s)}
   assert all((i in vals)!=(-i in vals) for i in range(1,N+1));assert all(any(v in vals for v in c) for c in clauses)
   chosen=[i for i in vals if 0<i<=n];assert len(chosen)==1 and chosen[0] in good
   r=rows[chosen[0]-1]
   if tag=='angular':
    q=metrics(tuple(r['abc']),F(r['nu']),F(r['W']));assert angular(r['id'],q,r['endpoint'])==r
   else:assert r in cycles()
   assert p(r);(out/(tag+'_'+name+'.witness.json')).write_text(json.dumps(r,indent=2));info['witness']=r
  print('CORE_RESULT',json.dumps(info),flush=True)
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--out');x=ap.parse_args();out=pathlib.Path(x.out) if x.out else None
 full=[metrics(abc,nu,W) for abc in it.product(range(-1,2),repeat=4) for nu in (F(1,10),F(1)) for W in map(F,(1,2,4,8))]
 rows=[angular(i,r,t) for i,r in enumerate(full) for t in ('U','V')]; cyc=cycles()
 # native on deduplicated exact angular rows: viscosity irrelevant to instantaneous geometry, keep both in CSV
 dedup=[r for r in rows if r['nu']=='1/10' or r['prior41']]
 f=lambda r,k:F(r[k])
 aq={
 'zero_volume_flux_weighted_adverse_raw_adverse':lambda r:r['rank3'] and r['high'] and f(r,'qmean')==0 and f(r,'moment')<0 and f(r,'raw_geometry')>0,
 'zero_volume_flux_weighted_favorable_raw_favorable':lambda r:r['rank3'] and r['high'] and f(r,'qmean')==0 and f(r,'moment')>0 and f(r,'raw_geometry')<0,
 'angular_operator_bound_violation':lambda r:abs(f(r,'ratio'))>f(r,'bound'),
 'prior41_endpoint_full_sphere_adverse':lambda r:r['prior41'] and f(r,'moment')<0 and f(r,'raw_geometry')>0,
 'prior41_endpoint_full_sphere_favorable':lambda r:r['prior41'] and f(r,'moment')>0 and f(r,'raw_geometry')<0,
 }
 cq={
 'closed_det_one_cycle_positive':lambda r:r['both_above_cap'] and f(r,'signed')>0,
 'closed_det_one_cycle_negative':lambda r:r['both_above_cap'] and f(r,'signed')<0,
 'closed_equal_traversal_speed_no_cancellation':lambda r:r['both_above_cap'] and r['compression_speed']==r['expansion_speed'] and f(r,'signed')!=0,
 'cycle_identity_violation':lambda r:f(r,'signed')!=f(r,'jumps')
 }
 summary={'angular_total':len(rows),'angular_native_total':len(dedup),'prior41_endpoints':sum(r['prior41'] for r in rows),'cycles':len(cyc),'all_angular_query_counts':{k:sum(p(r) for r in rows) for k,p in aq.items()},'native_angular_query_counts':{k:sum(p(r) for r in dedup) for k,p in aq.items()},'cycle_query_counts':{k:sum(p(r) for r in cyc) for k,p in cq.items()}}
 print('SUMMARY',json.dumps(summary),flush=True)
 if out:
  out.mkdir(parents=True,exist_ok=True)
  for tag,rr in [('angular_all',rows),('angular_native',dedup),('kinematic_cycles',cyc)]:
   (out/(tag+'.json')).write_text(json.dumps(rr,indent=2))
   with (out/(tag+'.csv')).open('w',newline='') as h:
    writer=csv.DictWriter(h,fieldnames=list(rr[0]));writer.writeheader();writer.writerows(rr)
  (out/'summary.json').write_text(json.dumps(summary,indent=2))
 audit(out,'angular',dedup,aq);audit(out,'kinematic',cyc,cq)
if __name__=='__main__':main()

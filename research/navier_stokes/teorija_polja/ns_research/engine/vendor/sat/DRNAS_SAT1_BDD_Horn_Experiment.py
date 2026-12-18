#!/usr/bin/env python3
"""Experimental BDD distance-guided SAT candidate search for DRNAS PCMAX.

No Github changes. SAT only after complete original CNF independent verification.
This is incomplete, no speed/generalization claim, never reports UNSAT.
"""
import argparse,random,time,sys,hashlib,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent))
from DRNAS_SAT1_Horn_Prototype import read_dimacs,extract_groups,horn_complete

class Machine:
 def __init__(self,root,nodes,yes,no,selectors):
  self.root=root;self.nodes=nodes;self.yes=yes;self.no=no;self.selectors=selectors


def extract_bdds(n,clauses,groups,gvars):
 node={}; children=set(); positive_units=set();negative_units=set()
 for c in clauses:
  if len(c)==1:
   (positive_units if c[0]>0 else negative_units).add(abs(c[0]))
 for c in clauses:
  if len(c)!=3: continue
  a=[x for x in c if abs(x) in gvars]
  if len(a)!=1: continue
  ends=[x for x in c if abs(x) not in gvars]
  if len(ends)!=2 or ends[0]>=0 or ends[1]<=0: continue
  parent=-ends[0]; child=ends[1]; x=abs(a[0]); key=1 if a[0]<0 else 0
  nd=node.setdefault(parent,[0,0,0]);
  if nd[0] and nd[0]!=x:raise RuntimeError('ambiguous selector')
  nd[0]=x
  if nd[1+key] and nd[1+key]!=child:raise RuntimeError('ambiguous transition')
  nd[1+key]=child
  children.add(child)
 roots=[p for p in node if p not in children]
 machines=[]; selectorowner={}; used_states=set()
 for root in roots:
  todo=[root];nd_list=[];ends=set();seen=set()
  while todo:
   q=todo.pop()
   if q in seen:continue
   seen.add(q)
   if q not in node:
    ends.add(q); continue
   x,lo,hi=node[q]
   if not lo or not hi:raise RuntimeError('incomplete')
   nd_list.append(q)
   todo.extend((lo,hi))
   if q in used_states:raise RuntimeError('shared')
   used_states.add(q)
  yes=[v for v in ends if v in positive_units];no=[v for v in ends if v in negative_units]
  if len(yes)!=1 or len(no)!=1 or len(ends)!=2:raise RuntimeError(f'bad terminals {len(yes)} {len(no)} {ends}')
  for q in nd_list:
   x=node[q][0]
   if x in selectorowner and selectorowner[x]!=len(machines):raise RuntimeError('shared selector')
   selectorowner[x]=len(machines)
  machines.append(Machine(root,nd_list,yes[0],no[0],set(node[q][0] for q in nd_list)))
 # topological bottom-up by dfs on each machine
 for m in machines:
  ordered=[];seen=set();visiting=set()
  def visit(p):
   if p not in node:return
   if p in seen:return
   if p in visiting:raise RuntimeError('cycle')
   visiting.add(p);_,lo,hi=node[p];visit(lo);visit(hi);visiting.remove(p)
   seen.add(p);ordered.append(p)
  visit(m.root);m.nodes=ordered
 return node,machines,selectorowner

def search(path, seconds=12, seed=1, max_restarts=200, max_horn_checks=20):
 start=time.perf_counter(); raw=Path(path).read_bytes();n,clauses=read_dimacs(path)
 groups,gvars=extract_groups(clauses)
 info={'name':Path(path).name,'source_sha256':hashlib.sha256(raw).hexdigest(),'nvars':n,'nclauses':len(clauses),'groups':len(groups)}
 if not all(sum(x>0 and x not in gvars for x in c)<=1 for c in clauses):
  return dict(info,status='UNSUPPORTED_NON_HORN')
 node,machines,selectorowner=extract_bdds(n,clauses,groups,gvars)
 info.update(machines=len(machines),bdd_states=len(node),group_sizes=[len(g) for g in groups])
 fixed={v:-1 for v in gvars};rng=random.Random(seed)
 forbidden={v:set() for v in gvars}
 for c in clauses:
  if len(c)==2 and all(x<0 and -x in gvars for x in c):
   a,b=-c[0],-c[1]
   forbidden[a].add(b);forbidden[b].add(a)
 def xconf(selected):
  return sum(len(forbidden[v]&selected) for v in selected)//2
 def mdist(mi, selected):
  m=machines[mi];dp={m.yes:0,m.no:100000}
  for p in m.nodes:
   x,lo,hi=node[p]; dp[p]=min(dp[lo]+(x==selected.get(x,0)),dp[hi]+(x!=selected.get(x,0)))
  return dp[m.root]
 def evaluate(sel):
  d=[mdist(i,sel) for i in range(len(machines))]
  return sum(d),d
 checked=0;iterations=0;best=100000;best_assign=None;first_zero_chosen=None
 for restart in range(max_restarts):
  if time.perf_counter()-start>=seconds:break
  chosen=[rng.choice(g) for g in groups]
  sel={v:0 for v in gvars}
  for v in chosen:sel[v]=1
  bdd_score,ds=evaluate(sel);selected=set(chosen)
  conflicts=xconf(selected);score=10*conflicts+bdd_score;t=0;tabu=[-1]*len(groups)
  while time.perf_counter()-start<seconds and t<min(1500, 20*len(groups)):
   iterations+=1
   if score<best:best=score;best_assign=chosen.copy()
   if score==0:
    if first_zero_chosen is None:first_zero_chosen=chosen.copy()
    fixed={v:-1 for v in gvars}
    for v in chosen:fixed[v]=1
    checked+=1
    model=horn_complete(n,clauses,fixed)
    if model is not None:
     info.update(status='SAT_VERIFIED',tested_complete_models=checked,elapsed_s=round(time.perf_counter()-start,3),restarts=restart,iterations=iterations,min_distance=0,chosen=chosen)
     return info,model
    if checked>=max_horn_checks:break
   # best-improving move among all options; compute only changed machines
   pick=None;pickscore=100000;pickds=None
   for j,g in enumerate(groups):
    old=chosen[j]; old_m=selectorowner.get(old)
    for new in g:
     if new==old:continue
     if iterations-tabu[j]<3 and rng.random()<.9:continue
     new_m=selectorowner.get(new)
     sel[old]=0;sel[new]=1
     changes={v:mdist(v,sel) for v in [old_m,new_m] if v is not None}
     change_conf=len(forbidden[new]&(selected-{old}))-len(forbidden[old]&(selected-{old}))
     s=score+sum(v-ds[k] for k,v in changes.items())+10*change_conf
     if s<pickscore or (s==pickscore and rng.random()<.2):
      pickscore=s;pick=(j,new,old);pickds=changes
     sel[new]=0;sel[old]=1
   if pick is None:break
   j,new,old=pick
   if pickscore>score+1 and t>len(groups)*3:break
   chosen[j]=new;sel[old]=0;sel[new]=1;selected.remove(old);selected.add(new)
   for k,v in pickds.items():ds[k]=v
   score=pickscore;tabu[j]=iterations;t+=1
 info.update(status='UNKNOWN_BUDGET',checked_complete_models=checked,elapsed_s=round(time.perf_counter()-start,3),iterations=iterations,best_objective=best,restarter_count=restart+1,first_zero_chosen=first_zero_chosen)
 return info

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('cnf');ap.add_argument('--seconds',type=float,default=12);ap.add_argument('--seed',type=int,default=1);ap.add_argument('--model-out');a=ap.parse_args()
 out=search(a.cnf,a.seconds,a.seed)
 if isinstance(out,tuple):
  info,model=out
  if a.model_out:
   Path(a.model_out).write_text('s SATISFIABLE\nv '+' '.join(str(model[v]*v) for v in range(1,info['nvars']+1))+' 0\n');info['model_file']=a.model_out
 else:info=out
 print(json.dumps(info,sort_keys=True,indent=2))

#!/usr/bin/env python3
"""Touched-clause UP on source clauses; copied conceptually from SAT12 presolve.
No source mutation, no new clause learning, and no UNSAT labeling.
"""
from collections import defaultdict,deque
class UnitPropagation:
 def __init__(self,n,clauses):
  self.n=n;self.clauses=[tuple(c) for c in clauses]
  self.neg_occ=defaultdict(list);self.roots=[]
  for i,c in enumerate(self.clauses):
   if len(c)==1:self.roots.append(c[0])
   for l in c:self.neg_occ[-l].append(i)
  self.has_empty=any(not c for c in self.clauses)
 def propagate(self,assumptions=()):
  a={};queue=deque();scans=0
  def add(l):
   v=abs(l);val=1 if l>0 else -1
   if v in a:return a[v]==val
   a[v]=val;queue.append(l);return True
  if self.has_empty:return True,a,scans
  for l in (*self.roots,*assumptions):
   if not add(l):return True,a,scans
  while queue:
   l=queue.popleft()
   for ci in self.neg_occ[l]:
    scans+=1;c=self.clauses[ci]
    rem=0;unknown=0;satisfied=False
    for x in c:
     val=a.get(abs(x),0)
     if val==(1 if x>0 else -1):satisfied=True;break
     if not val:
      unknown+=1;rem=x
      if unknown>1:break
    if satisfied or unknown>1:continue
    if unknown==0:return True,a,scans
    if not add(rem):return True,a,scans
  return False,a,scans

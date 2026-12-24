"""Recompute Q, phi and numerical Q jets from archived full 3D NS CSV.
Usage: python q_audit.py input.csv nu [end_time]
The derivative stencil fits local degree-four polynomial on actual nonuniform timestamps.
These are finite-grid finite-difference diagnostics, NOT exact continuum jets.
"""
import csv,sys,numpy as np
from fractions import Fraction
def audit(path,nu,end=float('inf')):
    with open(path) as f: rows=[{k:float(v) for k,v in x.items() if k not in ('tail_gate_pass','accepted_convergence_prefix')} for x in csv.DictReader(f) if float(x['t'])<=end+1e-10]
    for r in rows:
        r['Q']=2*r['E']*r['H']/(nu*r['Z']**2)
        r['phi']=max(r['H'],0)/(2*r['Z']**2)
        r['joint']=r['phi']+2*r['J']
    for i,r in enumerate(rows):
        ix=min(max(i-2,0),len(rows)-5);a=rows[ix:ix+5]
        dx=np.array([v['t']-r['t'] for v in a]);h=np.max(np.abs(dx))
        M=np.array([(dx/h)**k for k in range(5)])
        Q=np.array([v['Q'] for v in a])
        for k,key in [(1,'Qprime'),(2,'Qsecond')]:
            rhs=np.zeros(5);rhs[k]=1 if k==1 else 2
            r[key]=float(np.linalg.solve(M,rhs)@Q/h**k)
    return rows
if __name__=='__main__':
    rows=audit(sys.argv[1],float(Fraction(sys.argv[2])),float(sys.argv[3]) if len(sys.argv)>3 else float('inf'))
    writer=csv.DictWriter(sys.stdout,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)

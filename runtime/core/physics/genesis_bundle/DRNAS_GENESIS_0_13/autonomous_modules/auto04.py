"""Autonomous exact symmetric congruence search, research-only pilot."""
import sympy as S
from .audit04 import parse, digest, verify

def encode(M): return [[str(M[i,j]) for j in range(M.cols)] for i in range(M.rows)]
def discover(task):
    A=S.Matrix(parse(task)); n=A.rows; steps=[]
    def apply(T,reason):
        nonlocal A
        A=T.T*A*T
        steps.append({'transform':encode(T),'matrix':encode(A),'reason':reason})
    for i in range(n):
        p=next((j for j in range(i,n) if A[j,j]),None)
        if p is None:
            pair=next(((j,k) for j in range(i,n) for k in range(j+1,n) if A[j,k]),None)
            if pair is None: break
            j,k=pair; T=S.eye(n); T[k,j]=1; apply(T,'create_pivot'); p=j
        if p!=i:
            T=S.eye(n); T.col_swap(p,i); apply(T,'swap_pivot')
        T=S.eye(n)
        for j in range(i+1,n): T[i,j]=-A[i,j]/A[i,i]
        if T!=S.eye(n): apply(T,'eliminate_cross_terms')
    d=list(A.diagonal()); cert={'task_sha256':digest(task),'steps':steps,'inertia':[sum(bool(x>0) for x in d),sum(bool(x<0) for x in d),sum(bool(x==0) for x in d)]}
    # SymPy relational booleans are not integers: use explicit bool.
    if not verify(task,cert): return {'status':'UNKNOWN','claims':[]}
    return {'status':'LOCALLY_VERIFIED','certificate':cert,'claims':[], 'memory_write':'NOT_STORED'}

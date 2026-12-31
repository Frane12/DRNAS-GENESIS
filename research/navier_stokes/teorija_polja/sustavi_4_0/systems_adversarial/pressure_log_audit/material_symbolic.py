"""Independent exact product rule for the full forced-free material equation of q."""
import json
from pathlib import Path
import sympy as s
u=s.Matrix(s.symbols('u0:3'));b=s.Matrix(s.symbols('b0:3'));h=s.Matrix(s.symbols('h0:3'))
M=s.Matrix(3,3,s.symbols('m0:9'));nu=s.symbols('nu')
e=u.dot(u)/2;g=M.T*u;c=M*u
ut=-c-b+nu*h
et=u.dot(ut)
qt=2*et*u+2*e*ut
gradq=[2*g[j]*u+2*e*M[:,j] for j in range(3)]
lapq=2*(sum(M[i,j]**2 for i in range(3) for j in range(3))+u.dot(h))*u+4*M*g+2*e*h
transport=sum((u[j]*gradq[j] for j in range(3)),s.zeros(3,1))
rhs=-2*e*b-2*u.dot(b)*u-2*nu*sum(M[i,j]**2 for i in range(3) for j in range(3))*u-4*nu*M*g
assert all(s.expand(x)==0 for x in qt+transport-nu*lapq-rhs)
out={'material_q':'PASS','retained':['pressure','transport','laplacian','gradient-e times gradient-u','viscous gradient square']}
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
print(out)

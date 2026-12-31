"""Generic pointwise trace-free velocity gradient and all quartic tensor contractions."""
import json
from pathlib import Path
import sympy as s
u=s.Matrix(s.symbols('u0:3'))
a=s.symbols('a0:8')
M=s.Matrix([[a[0],a[1],a[2]],[a[3],a[4],a[5]],[a[6],a[7],-a[0]-a[4]]])
S=(M+M.T)/2
omega=s.Matrix([M[2,1]-M[1,2],M[0,2]-M[2,0],M[1,0]-M[0,1]])
c=M*u;g=M.T*u
cross=s.Matrix([[0,-u[2],u[1]],[u[2],0,-u[0]],[-u[1],u[0],0]])
T=(cross*S+(cross*S).T)/2
H=(u*omega.T+omega*u.T)/2-(u.dot(omega)/3)*s.eye(3)
ip=lambda x,y:s.expand(s.trace(x.T*y))
checks={
 'g_minus_c_is_u_cross_omega':g-c-u.cross(omega),
 'mixed_sign':4*ip(T,H)-c.dot(c)+g.dot(g),
 'H_squared':ip(H,H)-u.dot(u)*omega.dot(omega)/2-u.dot(omega)**2/6,
 'T_squared':8*ip(T,T)-8*u.dot(u)*ip(M,M)+6*c.dot(c)+6*g.dot(g)+u.dot(u)*omega.dot(omega)+3*u.dot(omega)**2}
for k,v in checks.items():
    values=list(v) if isinstance(v,s.MatrixBase) else [v]
    assert all(s.expand(x)==0 for x in values),k
out={k:'PASS' for k in checks}
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
print(out)

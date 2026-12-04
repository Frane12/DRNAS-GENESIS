#!/usr/bin/env python3
"""Exact reference for NS-GRAV-03. Not a registered NHC receipt."""
import json
import sympy as S

q,b = S.symbols("q beta",real=True)
A = S.Matrix([[0,1,0,0],[-q,-1,0,0],[0,0,-b,0],[0,0,0,-b]])
coeffs = S.symbols("p:10")
P = S.zeros(4)
idx = 0
for i in range(4):
    for j in range(i,4):
        P[i,j] = P[j,i] = coeffs[idx]
        idx += 1
Q = S.diag(q,1,2*b,2*b)
def check(ok,message):
    if not ok:
        raise RuntimeError(message)
sol = S.solve(list(A.T*P+P*A+Q),coeffs,dict=True)
check(len(sol)==1 and all(c in sol[0] for c in coeffs),"quadratic synthesis incomplete")
P = S.simplify(P.subs(sol[0]))
check(S.simplify(A.T*P+P*A+Q)==S.zeros(4),"Lyapunov identity failed")
def pd(M):
    return all(M[:k,:k].det()>0 for k in range(1,5))
checks=0
for q0 in [S.Rational(2)**i for i in range(-5,6)]:
    for b0 in [S.Rational(1,8),S.Rational(1,4),S.Rational(1,2),S.Rational(3,4),S.Integer(1)]:
        M=P.subs({q:q0,b:b0})
        B=A.subs({q:q0,b:b0})
        check(pd(M) and pd(-(B.T*M+M*B)),"rational stable control failed")
        checks += 1
B=A.subs({q:-2,b:S.Rational(1,2)})
C=A.subs({q:0,b:S.Rational(1,2)})
check(B.eigenvals()=={S.Integer(1):1,S.Integer(-2):1,S.Rational(-1,2):2},"unstable control failed")
check(C.eigenvals()=={S.Integer(0):1,S.Integer(-1):1,S.Rational(-1,2):2},"neutral control failed")
M=P.subs({q:1,b:S.Rational(1,2)})
check(pd(2*S.eye(4)-M),"simple decay bound failed")
print(json.dumps({"local_exact_reference":"PASS","positive_parameter_cases":checks,"controls":{"neutral":"PASS","unstable":"PASS"},"P":str(P),"dissipation":str(Q),"registered_nhc_certificate":False,"physical_validation":False}))

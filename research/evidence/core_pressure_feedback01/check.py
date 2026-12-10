"""Verify the control fields symbolically and audit Core's homogeneous scalar certificates."""
import argparse
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import sympy as sp


def control():
    a,b,c,d,x,y,z = sp.symbols('a b c d x y z', real=True)
    u=sp.Matrix([a*sp.sin(y), b*sp.sin(x), c*sp.cos(x)+d*sp.cos(y)])
    A=u.jacobian([x,y,z])
    om=sp.Matrix([A[2,1]-A[1,2], A[0,2]-A[2,0], A[1,0]-A[0,1]])
    p=a*b*sp.cos(x)*sp.cos(y)
    assert sp.trace(A)==0
    assert sp.simplify(sp.trace(A*A)+sp.diff(p,x,2)+sp.diff(p,y,2))==0
    def mean(expr):
        return sp.integrate(sp.expand(expr),(x,0,2*sp.pi),(y,0,2*sp.pi))/(2*sp.pi)**2
    B=mean((A*om).dot(A*om))
    P=mean(om.dot(sp.hessian(p,[x,y,z])*om))
    W=mean(om.dot(A*om))
    assert W==0 and sp.simplify(B-((a*c)**2+(b*d)**2)/4)==0
    assert sp.simplify(P+a*b*c*d/2)==0
    assert sp.factor(B-P)==(a*c+b*d)**2/4
    return {'B':str(sp.factor(B)),'P':str(sp.factor(P)),'W':str(W),'Wdot':str(sp.factor(B-P))}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('root','checker','out'):
        parser.add_argument(name,type=Path)
    args=parser.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    spec=importlib.util.spec_from_file_location('rational_checks',args.checker)
    checks=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(checks)
    row=checks.row
    # Integrated terms are in the same units. budget = K*E0/(2*nu).
    control_rows=[row({'Z':1,'Z0':-1,'diss':1,'work':-1},'='),
                  row({'work':1,'allowed':-1}),row({'allowed':1,'budget':-1})]
    general=[row({'net':1,'zw':-1,'geom':-1,'pressure':1,'visc':-1},'=')]
    goal={'net':1,'allow':-1}
    cases=[('control_uniform',control_rows,{'Z':1,'diss':1,'Z0':-1,'budget':-1},True),
           ('missing_geometry',control_rows[:1]+control_rows[2:],{'Z':1,'diss':1,'Z0':-1,'budget':-1},False),
           ('coupled_budget',general+[row({'zw':1,'geom':1,'pressure':-1,'visc':1,'allow':-1})],goal,True),
           ('pressure_sign_only',general+[row({'pressure':-1}),row({'visc':1}),row({'zw':1,'allow':-1})],goal,False)]
    summary={'fourier_control':control(),'core':{}}
    for name,premises,coeff,valid in cases:
        out=args.out/name
        out.mkdir(exist_ok=True)
        target=row(coeff)
        task={'schema_version':'1.0','action':'execute','summary':name,
              'user_message':'Provjeri bilancu proizvodnje enstrofije.',
              'assumptions':['Fizikalni članovi i funkcionalne ocjene izvedeni su odvojeno.'],
              'task':{'kind':'ns_lemma','premises':premises,'conclusion':target}}
        src=out/'input.json'
        src.write_text(json.dumps(task))
        proc=subprocess.run([sys.executable,str(args.root/'drnas.py'),'--file',str(src),'--out',
                            str(out/'state'),'--seconds','90'],capture_output=True,text=True,check=True,timeout=140)
        node=json.loads(proc.stdout)['ns_lemma']
        assert node['outcome']==('IMPLICATION_PROVED' if valid else 'IMPLICATION_REFUTED')
        cert=node['checked_claim']['certificate']
        checks.audit(premises,target,cert)
        (out/'certificate.json').write_text(json.dumps(cert,indent=2)+'\n')
        summary['core'][name]={k:node[k] for k in ('outcome','iterations')}
    (args.out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')


if __name__=='__main__':
    main()

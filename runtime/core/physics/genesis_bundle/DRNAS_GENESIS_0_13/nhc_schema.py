"""Typed publication schema. No untrusted free text in proof payloads.
Unknown top-level generator metadata is discarded. Nested proof objects are strict.
All accepted numeric leaves are exact rational values or bounded integer indices.
"""
import re
from fractions import Fraction

RATIONAL = re.compile(r'[+-]?[0-9]+(?:/[+-]?[0-9]+)?\Z', re.ASCII)

def require(ok):
    if not ok: raise ValueError('invalid certificate schema')

def integer(x):
    require(type(x) is int and abs(x) <= 10**6)
    return x

def rational(x):
    require(type(x) is int or (type(x) is str and len(x)<=4096 and RATIONAL.fullmatch(x)))
    return str(Fraction(x))

def seq(x, f, limit=10000):
    require(type(x) is list and len(x)<=limit)
    return [f(v) for v in x]

def vector(x): return seq(x,rational)
def matrix(x): return seq(x,vector,64)
def term(x):
    require(type(x) is list and len(x)==2)
    return [rational(x[0]),seq(x[1],integer,16)]
def polynomial(x): return seq(x,term)
def polynomials(x): return seq(x,polynomial,64)
def enum(x, vals):
    require(type(x) is str and x in vals)
    return x

def proof(c, depth=0):
    require(depth<=20 and type(c) is dict)
    op=enum(c.get('op'),('even_monomials','bernstein','witness','square_factor','split','sos','affine_transfer'))
    fields={'even_monomials':(), 'bernstein':(), 'witness':('point',), 'square_factor':('factors','residual','proof'), 'split':('axis','children'), 'sos':('squares',), 'affine_transfer':('proof',)}[op]
    require(set(c)=={'op',*fields})
    if op=='witness': return {'op':op,'point':vector(c['point'])}
    if op=='square_factor': return {'op':op,'factors':polynomials(c['factors']),'residual':polynomial(c['residual']),'proof':proof(c['proof'],depth+1)}
    if op=='affine_transfer':
        require(depth==0)
        return {'op':op,'proof':proof(c['proof'],depth+1)}
    if op=='sos':
        def item(z):
            require(type(z) is list and len(z)==2)
            return [rational(z[0]),seq(z[1],term,128)]
        require(type(c['squares']) is list and 1<=len(c['squares'])<=64)
        return {'op':op,'squares':seq(c['squares'],item,64)}
    if op=='split':
        require(type(c['children']) is list and len(c['children'])==2)
        return {'op':op,'axis':integer(c['axis']),'children':[proof(z,depth+1) for z in c['children']]}
    return {'op':op}

def boolean(x):
    require(type(x) is bool); return x

def project(method,t,c):
    """Rebuild only fields whose semantics are supported by the exact auditor."""
    p={'task_sha256':c['task_sha256']}
    if method=='core_native':
        from audit_core_native import project as core_project
        return core_project(t,c)
    elif method=='structure':
        from structure_domain import project as structure_project
        return structure_project(t,c)
    elif method=='navier_stokes':
        if 'method' in c:
            from integration.ns_extensions import project as project_ns_extension
            return project_ns_extension(t,c)
        status=enum(c['status'],('NS_PLANAR_REDUCTION_VERIFIED','NS_PERIODIC_REGULARITY_CERTIFIED'))
        p['status']=status
        if status=='NS_PLANAR_REDUCTION_VERIFIED':
            p['axis']=integer(c['axis']);require(0<=p['axis']<=2)
        else:
            p.update(alpha=rational(c['alpha']),beta=rational(c['beta']),cap=rational(c['cap']),ratio_upper_ppm=integer(c['ratio_upper_ppm']))
            require(0<=p['ratio_upper_ppm']<=1_000_000)
            if 'majorant' in c:
                require(t.get('max_order')==3)
                p.update(majorant=enum(c['majorant'],('vector_abel',)),gamma=rational(c['gamma']),third_variant=enum(c['third_variant'],('none','cc','full')))
        require(set(c)==set(p))
    elif method=='transform':
        p.update(claim=c['claim'],forward=polynomials(c['forward']),inverse=polynomials(c['inverse']),normal_field=polynomials(c['normal_field']))
    elif method=='discovery':
        p.update(kind=c['kind'],polynomial=polynomial(c['polynomial']),lie=polynomial(c['lie']))
        if c['kind']=='lyapunov':
            p.update(claim=c['claim'],chain=seq(c.get('chain',[]),lambda z:seq(z,integer,3)))
            if 'method' in c:
                p['method']=enum(c['method'],('mixed_sos','polynomial_conjugacy','triangular_sos'))
                if p['method']=='mixed_sos':
                    def strict_sos(obj):
                        require(type(obj) is dict and set(obj)=={'epsilon','squares'})
                        def item(z):
                            require(type(z) is list and len(z)==2)
                            return [rational(z[0]),seq(z[1],term,128)]
                        return {'epsilon':rational(obj['epsilon']),'squares':seq(obj['squares'],item,1024)}
                    p.update(positive=strict_sos(c['positive']),dissipation=strict_sos(c['dissipation']))
                elif p['method']=='polynomial_conjugacy':
                    p.update(map=polynomials(c['map']),inverse=polynomials(c['inverse']),A=matrix(c['A']),P=matrix(c['P']))
                else:
                    def forcing(z):
                        require(type(z) is list and len(z)==2)
                        return [integer(z[0]),rational(z[1])]
                    p.update(map=polynomials(c['map']),a=rational(c['a']),b=rational(c['b']),forcing=seq(c['forcing'],forcing,2))
                require(set(c)==set(p))
    elif method=='reasoning':
        p['status']=c['status']; kind=t['kind']
        if kind=='linear':
            p['method']=enum(c['method'],('minus_one','routh_hurwitz'))
            if p['method']=='routh_hurwitz':p.update(coefficients=vector(c['coefficients']),minors=vector(c['minors']))
        elif kind=='nonnegative':p['proof']=proof(c['proof'])
        elif kind=='algebra':p['multipliers']=polynomials(c['multipliers'])
        elif kind=='nonlinear':p.update(P=matrix(c['P']),epsilon=rational(c['epsilon']),tail=rational(c['tail']))
        else:raise ValueError('unknown reasoning kind')
    elif method=='ym_dimension':
        require(set(c)=={'task_sha256','status','vector'})
        p.update(status=enum(c['status'],('DIMENSION_MATCH','DIMENSION_MISMATCH')),vector=seq(c['vector'],integer,7))
    elif method=='ym_hamiltonian':
        require(set(c)=={'task_sha256','status','field','lie'})
        p.update(status=enum(c['status'],('HAMILTONIAN_CONSERVATION',)),field=polynomials(c['field']),lie=polynomial(c['lie']))
    elif method=='ym_tidal':
        require(set(c)=={'task_sha256','status','maximum_squared','witness_squared','gap'})
        require(type(c['witness_squared']) is list and len(c['witness_squared'])==3)
        p.update(status=enum(c['status'],('TIDAL_BOUND_VALID','TIDAL_BOUND_COUNTEREXAMPLE')),maximum_squared=rational(c['maximum_squared']),witness_squared=vector(c['witness_squared']),gap=rational(c['gap']))
    elif method=='ym_su2':
        require(set(c)=={'task_sha256','status','components'} and type(c['components']) is list and len(c['components'])==3)
        p.update(status=enum(c['status'],('SU2_LOCAL_CURVATURE',)),components=vector(c['components']))
    elif method=='ym_static_mixture':
        require(set(c)=={'task_sha256','status','a','formal_mean','formal_variance'})
        p.update(status=enum(c['status'],('STATIC_MIXTURE_PARAMETERS_VALID','STATIC_MIXTURE_PARAMETERS_INVALID')),a=rational(c['a']),formal_mean=rational(c['formal_mean']),formal_variance=rational(c['formal_variance']))
    elif method=='rg2':
        status=enum(c['status'],('RG2_COEFFICIENTS_CERTIFIED','RG2_SIGN_REFUTED','RG2_HYPERCHARGE_FIXED_POINT_EXCLUDED'));p['status']=status
        if status=='RG2_SIGN_REFUTED':p.update(x=vector(c['x']),z=vector(c['z']),value=rational(c['value']))
        elif status=='RG2_HYPERCHARGE_FIXED_POINT_EXCLUDED':p.update(lower=rational(c['lower']))
        else:p.update(b=vector(c['b']),B=matrix(c['B']),D=matrix(c['D']),bounds=matrix(c['bounds']))
        require(set(c)==set(p))
    elif method=='rg':
        status=enum(c['status'],('RG_ONE_LOOP_CERTIFIED','RG_REQUIREMENT_REFUTED'));p['status']=status
        if status=='RG_REQUIREMENT_REFUTED':
            p.update(group=integer(c['group']),criterion=enum(c['criterion'],('AF','WINDOW')),value=rational(c['value']))
        else:
            for key,f in [('betas',rational),('inverse_end_formal',rational),('asymptotically_free',boolean),('window_ok',boolean),('floor_tau',lambda v:None if v is None else rational(v)),('landau_tau',lambda v:None if v is None else rational(v))]:
                require(type(c[key]) is list and len(c[key])==3);p[key]=seq(c[key],f,3)
        require(set(c)==set(p))
    elif method=='mass':
        status=enum(c['status'],('MASS_STRUCTURE_CERTIFIED','MASS_SPECTRUM_CERTIFIED','FULL_MASS_OBSTRUCTED'));p['status']=status
        if status=='FULL_MASS_OBSTRUCTED':
            w=c['witness'];require(type(w) is list and len(w)==5 and type(w[2]) is int and w[2] in (-1,1));p['witness']=seq(w,integer,5)
        else:
            p.update(vev_squared=rational(c['vev_squared']),higgs_mass_squared=integer(c['higgs_mass_squared']),unbroken_dimension=integer(c['unbroken_dimension']),weyl_components=integer(c['weyl_components']),generic_massless=integer(c['generic_massless']),sample_massless=integer(c['sample_massless']))
            def block(b):
                keys={'sector','rows','columns','generic_rank'}|({'matrix','gram_polynomial','sample_rank'} if status=='MASS_SPECTRUM_CERTIFIED' else set())
                require(type(b) is dict and set(b)==keys)
                def pair(x):
                    require(type(x) is list and len(x)==2);return seq(x,integer,2)
                out={'sector':pair(b['sector']),'rows':seq(b['rows'],pair,12),'columns':seq(b['columns'],integer,6),'generic_rank':integer(b['generic_rank'])}
                if status=='MASS_SPECTRUM_CERTIFIED':out.update(matrix=seq(b['matrix'],lambda x:seq(x,integer,6),12),gram_polynomial=seq(b['gram_polynomial'],rational,7),sample_rank=integer(b['sample_rank']))
                return out
            p['blocks']=seq(c['blocks'],block,18)
        require(set(c)==set(p))
    elif method=='spectrum':
        from spectrum_domain import REPS,CONDITIONS,MAX_RESULTS
        status=enum(c['status'],('FINITE_SPECTRUM_SET_CERTIFIED','SPECTRUM_CERTIFIED','SPECTRUM_REFUTED'));p['status']=status
        def field(x):
            require(type(x) is list and len(x)==2);return [enum(x[0],REPS),integer(x[1])]
        def edges(x):
            def edge(z):
                require(type(z) is list and len(z)==3);return seq(z,integer,3)
            return seq(x,edge,30)
        def item(x):
            require(type(x) is dict and set(x)=={'fields','yukawa_edges'});return {'fields':seq(x['fields'],field,6),'yukawa_edges':edges(x['yukawa_edges'])}
        if status=='FINITE_SPECTRUM_SET_CERTIFIED':p['spectra']=seq(c['spectra'],item,MAX_RESULTS)
        elif status=='SPECTRUM_CERTIFIED':p['yukawa_edges']=edges(c['yukawa_edges'])
        else:
            w=c['witness'];require(type(w) is list and len(w)==2);p['witness']=[enum(w[0],CONDITIONS),integer(w[1])]
        require(set(c)==set(p))
    elif method=='anomaly':
        status=enum(c['status'],('CHARGE_FAMILY_CERTIFIED','CHARGE_ASSIGNMENT_CERTIFIED','CHARGE_ASSIGNMENT_REFUTED'));p['status']=status
        if status=='CHARGE_FAMILY_CERTIFIED':
            p.update(free_columns=seq(c['free_columns'],integer,7),basis=seq(c['basis'],lambda v:seq(v,rational,7),7),cubic=seq(c['cubic'],term,128))
            f=c['factorization'];require(type(f) is list and len(f) in (0,2));p['factorization']=[rational(f[0]),seq(f[1],lambda v:seq(v,rational,7),3)] if f else []
        elif status=='CHARGE_ASSIGNMENT_REFUTED':
            from anomaly_domain import CONDITIONS
            w=c['witness'];require(type(w) is list and len(w)==2);p['witness']=[enum(w[0],CONDITIONS),rational(w[1])]
        require(set(c)==set(p))
    elif method=='product_gauge':
        status=enum(c['status'],('GAUGE_SECTOR_BASIS','GAUGE_POLYNOMIAL_INVARIANT','GAUGE_POLYNOMIAL_REFUTED','HIGGS_POTENTIAL_MINIMUM'))
        p['status']=status
        if status=='GAUGE_SECTOR_BASIS':p.update(basis=seq(c['basis'],lambda v:seq(v,rational,384),384),nullity=integer(c['nullity']))
        elif status=='GAUGE_POLYNOMIAL_REFUTED':
            w=c['witness'];require(type(w) is list and len(w)==3);p['witness']=[integer(w[0]),integer(w[1]),rational(w[2])]
        elif status=='HIGGS_POTENTIAL_MINIMUM':p.update(radius_squared=rational(c['radius_squared']),minimum=rational(c['minimum']),hessian=seq(c['hessian'],rational,4),unbroken_ew_dimension=integer(c['unbroken_ew_dimension']))
        require(set(c)==set(p))
    elif method=='nonabelian':
        status=enum(c['status'],('YM_PAIR_CERTIFIED','YM_PAIR_REFUTED','YM_FAMILY_CERTIFIED'))
        if status=='YM_FAMILY_CERTIFIED':
            require(t['mode']=='family' and set(c)=={'task_sha256','status','tensor_family','action_family'})
            p.update(status=status,tensor_family=seq(c['tensor_family'],lambda r:seq(r,rational,3),3),action_family=seq(c['action_family'],lambda r:seq(r,rational,3),6))
            return p
        require(t['mode']!='family')
        require(set(c)=={'task_sha256','status','tensor','action'} | ({'witness'} if status=='YM_PAIR_REFUTED' else {'ranks'} if t['mode']=='synthesize' else set()))
        p.update(status=status,tensor=seq(c['tensor'],rational,3),action=seq(c['action'],rational,6))
        if t['mode']=='synthesize' and status=='YM_PAIR_CERTIFIED':p['ranks']=seq(c['ranks'],integer,2)
        if status=='YM_PAIR_REFUTED':
            w=c['witness'];require(type(w) is dict and set(w)=={'component','jets','value'})
            p['witness']={'component':integer(w['component']),'jets':seq(w['jets'],lambda r:seq(r,rational,8),8),'value':rational(w['value'])}
    elif method=='gauge':
        status=enum(c['status'],('VARIATIONAL_SYMMETRY_CERTIFIED','VARIATIONAL_SYMMETRY_REFUTED'))
        has_current=status=='VARIATIONAL_SYMMETRY_CERTIFIED' and t['family']=='scalar'
        require(set(c)=={'task_sha256','status','lagrangian','generator'} | ({'current'} if has_current else {'witness'} if status=='VARIATIONAL_SYMMETRY_REFUTED' else set()))
        p.update(status=status,lagrangian=seq(c['lagrangian'],term,128),generator=matrix(c['generator']))
        if has_current:p['current']=seq(c['current'],lambda x:seq(x,term,128),2)
        if status=='VARIATIONAL_SYMMETRY_REFUTED':
            w=c['witness'];require(type(w) is dict and set(w)=={'component','point','value'})
            p['witness']={'component':integer(w['component']),'point':seq(w['point'],rational,12),'value':rational(w['value'])}
    elif method=='noether':
        status=enum(c['status'],('NOETHER_IDENTITY_CERTIFIED','NOETHER_IDENTITY_REFUTED'))
        require(set(c)=={'task_sha256','status','candidate'} | ({'witness'} if status=='NOETHER_IDENTITY_REFUTED' else set()))
        raw=c['candidate'];require(type(raw) is dict and set(raw)=={'Q','Jt','Jx'})
        p.update(status=status,candidate={k:seq(raw[k],term,128) for k in ('Q','Jt','Jx')})
        if status=='NOETHER_IDENTITY_REFUTED':
            w=c['witness'];require(type(w) is dict and set(w) in ({'index','value'},{'point','value'}))
            p['witness']={'value':rational(w['value'])}
            if 'index' in w:p['witness']['index']=seq(w['index'],integer,8)
            else:p['witness']['point']=seq(w['point'],rational,8)
    elif method=='invariant':
        status=enum(c['status'],('INVARIANT_CERTIFIED','INVARIANT_REFUTED'))
        require(set(c)=={'task_sha256','status','candidate'} | ({'witness'} if status=='INVARIANT_REFUTED' else set()))
        kind=enum(t['kind'],('ode','operator'))
        p.update(status=status,candidate=seq(c['candidate'],term,128) if kind=='ode' else matrix(c['candidate']))
        if status=='INVARIANT_REFUTED':
            w=c['witness'];require(type(w) is dict and (set(w)=={'index','value'} or (kind=='ode' and set(w)=={'point','value'})))
            p['witness']={'value':rational(w['value'])}
            if 'index' in w:p['witness']['index']=seq(w['index'],integer,4)
            else:p['witness']['point']=seq(w['point'],rational,4)
    elif method=='universal':
        p.update(status=c['status'],domain=enum(c['domain'],('continuous','discrete')),transform=enum(c['transform'],('identity','first_order_lift')))
        if c['status']=='CERTIFIED_STABLE':p['P']=matrix(c['P'])
        elif c.get('method')=='quadratic_stability_test':p.update(method='quadratic_stability_test',margins=vector(c['margins']))
        else:
            require(c.get('method','spectral_witness')=='spectral_witness')
            p.update(method='spectral_witness',e=vector(c['e']),v_re=vector(c['v_re']),v_im=vector(c['v_im']))
    elif method=='observer':
        require(type(c['schema']) is int and c['schema']==1)
        p.update(schema=1,status='DERIVED',rank=integer(c['rank']),lorentz_norm=rational(c['lorentz_norm']),observer_norm=rational(c['observer_norm']),bins=vector(c['bins']),nonzero=boolean(c['nonzero']),collision=boolean(c['collision']))
    else:raise ValueError('unknown adapter')
    return p

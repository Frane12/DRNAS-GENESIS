"""Audit explicit cap schedules, independent of the greedy cap selection."""
from fractions import Fraction as F
from math import ceil
from . import ns62,ns61,ns60,ns_fourier as ns

def audit(task,cert,trace):
    try:
        if set(cert)!={'method','task_sha256','alpha','beta','refine','delta','peak_upper_ppm','intervals','schedule'}:return False
        version=ns62.SIGNED_VERSION if task.get('method')=='signed_bootstrap' else ns62.VERSION
        if cert['task_sha256']!=ns61.digest(task) or cert['method']!=version:return False
        if type(trace) is not list or len(trace)>512 or any(type(cert[k]) is not int for k in ('refine','peak_upper_ppm','intervals')):return False
        _,order,w=ns.parse(task)
        a,b,d=(ns.rational(cert[k]) for k in ('alpha','beta','delta'))
        if order!=3 or d not in ns62.RESERVES or not ns60.valid_recipe(a,b,F(0),'none'):return False
        ref=ns60.recipe(w,a,b,F(0),'none')
        if ns.initial(ref)!=ns.initial(w) or any(ns.dot(k,v) for (k,_,_,_),v in ref.items()):return False
        defect=ns60.direct_defect(ref)
        rows=(ns62.signed_rows(ref,defect,w,cert['refine'])[0]
              if version==ns62.SIGNED_VERSION else ns62.rows(ref,defect,w,cert['refine']))
        if len(rows)!=len(trace) or len(trace)!=cert['intervals']:return False
        x=F(0);mx=0
        for (start,end,m,j),record in zip(rows,trace):
            if type(record) is not dict or set(record)!={'start','end','cap','peak_ppm','endpoint_ppm'}:return False
            if any(type(record[k]) is not int for k in ('peak_ppm','endpoint_ppm')):return False
            q=ns.rational(record['cap'])
            if q not in ns62.CAPS or not x<q or q+d>=1:return False
            if record['start']!=str(start) or record['end']!=(str(end) if end is not None else 'infinity'):return False
            e=ns62.exp_upper(ns61.up(j/(1-q-d)))
            if e is None:return False
            peak=ns61.up((x+m)*e)
            if not peak<q or record['peak_ppm']!=ceil(peak*ns62.PPM):return False
            decay=ns61.expneg(d*(end-start))[1] if end is not None else F(1)
            x=ns61.up((x*decay+m)*e)
            if record['endpoint_ppm']!=ceil(x*ns62.PPM):return False
            mx=max(mx,ceil(peak*ns62.PPM))
        return mx==cert['peak_upper_ppm']
    except (ValueError,TypeError,KeyError,ArithmeticError):return False


def audit_strain(task,cert):
    """Replay supplied H1 cap schedule, without invoking candidate search."""
    try:
        if set(cert)!={'method','task_sha256','alpha','beta','refine','cap','intervals','schedule'}:
            return False
        if cert['method']!=ns62.STRAIN_VERSION or cert['task_sha256']!=ns61.digest(task):
            return False
        if task.get('method')!='strain_bootstrap' or F(cert['cap'])!=ns62.STRAIN_CAP:
            return False
        if type(cert['intervals']) is not int or not 1<=cert['intervals']<=1024:
            return False
        trace=cert['schedule']
        if type(trace) is not list or len(trace)!=cert['intervals']:
            return False
        _,order,w=ns.parse(task)
        a,b=map(ns.rational,(cert['alpha'],cert['beta']))
        if order!=3 or not ns60.valid_recipe(a,b,F(0),'none'):
            return False
        ref=ns60.recipe(w,a,b,F(0),'none')
        if ns.initial(ref)!=ns.initial(w) or any(ns.dot(k,v) for (k,_,_,_),v in ref.items()):
            return False
        if any(ref.get((tuple(-i for i in k),r,h,p))!=tuple((-1)**p*i for i in v)
               for (k,r,h,p),v in ref.items()):
            return False
        defect=ns60.direct_defect(ref)
        x=F(0);count=0;last=None
        for t,end,m,g,old_m,old_g in ns62.strain_rows(ref,defect,w,cert['refine']):
            if count>=len(trace):return False
            e=ns62.exp_upper(g)
            if e is None:return False
            peak=ns61.up((x+m)*e)
            if not peak<ns62.STRAIN_CAP:return False
            expected={'start':str(t),'end':str(end) if end is not None else 'infinity',
                      'mass':str(m),'growth':str(g),'abel_mass':str(old_m),
                      'abel_growth':str(old_g),'peak':str(peak)}
            if trace[count]!=expected:return False
            x=peak;count+=1;last=end
        return count==len(trace) and last is None
    except (ValueError,TypeError,KeyError,ArithmeticError,IndexError):
        return False


def audit_adaptive(task,cert):
    """Rebuild all interval bounds and independently replay the supplied choices."""
    try:
        if set(cert)!={'method','task_sha256','alpha','beta','refine','intervals','schedule'}:
            return False
        if cert['method']!=ns62.ADAPTIVE_VERSION or cert['task_sha256']!=ns61.digest(task):
            return False
        if task.get('method')!='adaptive_bootstrap':return False
        if type(cert['intervals']) is not int or not 1<=cert['intervals']<=1024:return False
        trace=cert['schedule']
        if type(trace) is not list or len(trace)!=cert['intervals']:return False
        _,order,w=ns.parse(task)
        a,b=map(ns.rational,(cert['alpha'],cert['beta']))
        if order!=3 or not ns60.valid_recipe(a,b,F(0),'none'):return False
        ref=ns60.recipe(w,a,b,F(0),'none')
        if ns.initial(ref)!=ns.initial(w) or any(ns.dot(k,v) for (k,_,_,_),v in ref.items()):return False
        if any(ref.get((tuple(-i for i in k),r,h,p))!=tuple((-1)**p*i for i in v)
               for (k,r,h,p),v in ref.items()):return False
        defect=ns60.direct_defect(ref)
        x=F(0);count=0;last=None
        for t,end,m,g,old_m,old_g in ns62.strain_rows(ref,defect,w,cert['refine']):
            if count>=len(trace):return False
            record=trace[count]
            if type(record) is not dict:return False
            q=ns.rational(record['cap']);M=record['split']
            if q not in ns62.ADAPTIVE_CAPS or type(M) is not int or M not in ns62.ADAPTIVE_SPLITS:
                return False
            A2,B=ns62.adaptive_constants(M)
            slack=1-B*q
            if slack<=0:return False
            d=slack if M==0 else slack/2
            extra=F(0) if M==0 else A2*q*q/(4*d)
            if end is None and extra:return False
            dt=end-t if end is not None else None
            growth=g if dt is None else ns61.up(g+extra*dt)
            e=ns62.exp_upper(growth)
            if e is None:return False
            peak=ns61.up((x+m)*e)
            if not peak<q:return False
            endpoint=peak if dt is None else ns61.up((x*ns61.expneg(d*dt)[1]+m)*e)
            expected={'start':str(t),'end':str(end) if end is not None else 'infinity',
                      'mass':str(m),'growth':str(g),'cap':str(q),'split':M,
                      'reserve':str(d),'extra_rate':str(extra),'peak':str(peak),
                      'endpoint':str(endpoint)}
            if record!=expected:return False
            x=endpoint;count+=1;last=end
        return count==len(trace) and last is None
    except (ValueError,TypeError,KeyError,ArithmeticError,IndexError):
        return False


def audit_renewal(task,cert):
    """Reconstruct each local reference; replay the full, continuous error ledger."""
    try:
        if set(cert)!={'method','task_sha256','degree','mode_limit','max_step','intervals','schedule'}:
            return False
        if task.get('method')!='renewal_bootstrap' or cert['method']!=ns62.RENEWAL_VERSION:
            return False
        if cert['task_sha256']!=ns61.digest(task):return False
        degree,limit=cert['degree'],cert['mode_limit']
        max_step=ns.rational(cert['max_step'])
        if type(degree) is not int or type(limit) is not int or (degree,limit,max_step) not in ns62.RENEWAL_POLICIES:
            return False
        trace=cert['schedule']
        if type(trace) is not list or type(cert['intervals']) is not int:
            return False
        if not 3<=len(trace)<=ns62.RENEWAL_MAX_STAGES+1 or len(trace)!=cert['intervals']:
            return False
        _,order,w=ns.parse(task)
        if order!=3:return False
        state=ns.initial(w);t=F(0);x=F(0)
        for i,record in enumerate(trace):
            if type(record) is not dict or record.get('start')!=str(t) or record.get('initial_bound')!=str(x):
                return False
            final=i==len(trace)-1
            if final:
                if record.get('kind')!='heat_tail' or record.get('end')!='infinity':return False
                end=None;m,g=ns62.renewal_tail(state)
            else:
                if record.get('kind')!='renewal':return False
                end=F(record['end']);dt=end-t
                if dt not in tuple(max_step/2**j for j in range(6)):return False
                ref,defect=ns62.renewal_recipe(state,degree,limit)
                if ns.initial(ref)!=state:return False
                if any(k==ns.ZERO or ns.dot(k,v) or
                       ref.get((tuple(-j for j in k),r,h,p))!=tuple((-1)**p*z for z in v)
                       for (k,r,h,p),v in ref.items()):
                    return False
                m,g=ns62.renewal_integrals(ref,defect,dt)
            q=ns.rational(record['cap']);M=record['split']
            if q not in ns62.ADAPTIVE_CAPS or type(M) is not int or M not in ns62.ADAPTIVE_SPLITS:
                return False
            if final and M!=0:return False
            A2,B=ns62.adaptive_constants(M)
            slack=1-B*q
            if slack<=0:return False
            d=slack if M==0 else slack/2
            extra=F(0) if M==0 else A2*q*q/(4*d)
            growth=g if final else ns61.up(g+extra*dt)
            e=ns62.exp_upper(growth)
            if e is None:return False
            peak=ns61.up((x+m)*e)
            if not peak<q:return False
            endpoint=peak if final else ns61.up((x*ns61.expneg(d*dt)[1]+m)*e)
            expected={'start':str(t),'end':'infinity' if final else str(end),
                      'mass':str(m),'growth':str(g),'cap':str(q),'split':M,
                      'reserve':str(d),'extra_rate':str(extra),'peak':str(peak),
                      'endpoint':str(endpoint),'initial_bound':str(x)}
            if final:
                expected['kind']='heat_tail'
            else:
                nxt,jump=ns62.renewal_endpoint(ref,dt,limit)
                carried=ns61.up(endpoint+jump)
                expected.update(kind='renewal',jump=str(jump),next_bound=str(carried),
                                reference_terms=len(ref),residual_terms=len(defect),
                                next_modes=len(nxt))
            if record!=expected:return False
            if not final:state,t,x=nxt,end,carried
        return True
    except (ValueError,TypeError,KeyError,ArithmeticError,IndexError,OverflowError):
        return False


def audit_matrix(task,cert):
    """Replay the actual chosen matrix rectangles and every band interface."""
    try:
        if set(cert)!={'method','task_sha256','degree','mode_limit','max_step','split','intervals','schedule'}:
            return False
        if task.get('method')!='matrix_bootstrap' or cert['method']!=ns62.MATRIX_VERSION:
            return False
        if cert['task_sha256']!=ns61.digest(task):return False
        degree,limit,M=cert['degree'],cert['mode_limit'],cert['split']
        max_step=ns.rational(cert['max_step'])
        if any(type(v) is not int for v in (degree,limit,M)) or (degree,limit,max_step,M) not in ns62.MATRIX_POLICIES:
            return False
        trace=cert['schedule']
        if type(trace) is not list or type(cert['intervals']) is not int:
            return False
        if not 3<=len(trace)<=ns62.RENEWAL_MAX_STAGES+1 or len(trace)!=cert['intervals']:
            return False
        _,order,w=ns.parse(task)
        if order!=3:return False
        state=ns.initial(w);t=F(0);x=[F(0),F(0)]
        for i,record in enumerate(trace):
            if type(record) is not dict or record.get('start')!=str(t) or record.get('initial_bounds')!=list(map(str,x)):
                return False
            final=i==len(trace)-1
            if final:
                if record.get('kind')!='heat_tail' or record.get('end')!='infinity' or record.get('split')!=0:
                    return False
                total=ns60.sqrt_upper(sum(a*a for a in x))
                m,g=ns62.renewal_tail(state)
                q=ns.rational(record['cap'])
                expected=ns62.adaptive_step(total,t,None,m,g,q,0)
                if expected is None:return False
                expected.update(kind='heat_tail',initial_bounds=list(map(str,x)),initial_bound=str(total))
            else:
                if record.get('kind')!='matrix_renewal':return False
                end=F(record['end']);dt=end-t
                if dt not in tuple(max_step/2**j for j in range(6)):return False
                ref,defect=ns62.renewal_recipe(state,degree,limit)
                if ns.initial(ref)!=state:return False
                if any(k==ns.ZERO or ns.dot(k,v) or
                       ref.get((tuple(-j for j in k),r,h,p))!=tuple((-1)**p*z for z in v)
                       for (k,r,h,p),v in ref.items()):
                    return False
                rates,mass=ns62.matrix_interval(ns62.matrix_coefficients(ref,defect,M),dt)
                caps=record['caps']
                if type(caps) is not list or len(caps)!=2:return False
                q=tuple(map(ns.rational,caps))
                expected=ns62.matrix_step(x,t,end,rates,mass,q,M)
                if expected is None:return False
                nxt,jump=ns62.matrix_interface(ref,dt,limit,M)
                carried=[ns61.up(F(expected['endpoint'][j])+jump[j]) for j in range(2)]
                expected.update(jumps=list(map(str,jump)),next_bounds=list(map(str,carried)),
                                reference_terms=len(ref),residual_terms=len(defect),next_modes=len(nxt))
            if record!=expected:return False
            if not final:state,t,x=nxt,end,carried
        return True
    except (ValueError,TypeError,KeyError,ArithmeticError,IndexError,OverflowError):
        return False


def audit_energy_matrix(task,cert,triad=False):
    """Independent schedule replay; reconstruct signed blocks and full residual."""
    try:
        if set(cert)!={'method','task_sha256','degree','mode_limit','max_step','matrix_split','intervals','schedule'}:
            return False
        method='triad_bootstrap' if triad else 'energy_matrix_bootstrap'
        version=ns62.TRIAD_VERSION if triad else ns62.ENERGY_MATRIX_VERSION
        if task.get('method')!=method or cert['method']!=version:return False
        if cert['task_sha256']!=ns61.digest(task):return False
        degree,limit,M=cert['degree'],cert['mode_limit'],cert['matrix_split']
        max_step=ns.rational(cert['max_step'])
        if any(type(v) is not int for v in (degree,limit,M)) or (degree,limit,max_step,M) not in ns62.ENERGY_MATRIX_POLICIES:return False
        trace=cert['schedule']
        if type(trace) is not list or type(cert['intervals']) is not int:return False
        if not 3<=len(trace)<=ns62.RENEWAL_MAX_STAGES+1 or len(trace)!=cert['intervals']:return False
        _,order,w=ns.parse(task)
        if order!=3:return False
        state=ns.initial(w);t=F(0);x=F(0)
        for i,record in enumerate(trace):
            if type(record) is not dict or record.get('start')!=str(t) or record.get('initial_bound')!=str(x):return False
            final=i==len(trace)-1
            q=ns.rational(record['cap']);N=record['split']
            if final:
                if record.get('kind')!='heat_tail' or record.get('end')!='infinity' or N!=0:return False
                m,g=ns62.renewal_tail(state)
                expected=ns62.adaptive_step(x,t,None,m,g,q,0)
                if expected is None:return False
                expected.update(kind='heat_tail',initial_bound=str(x))
            else:
                if record.get('kind') not in (('energy_matrix_renewal','triad_renewal') if triad else ('energy_matrix_renewal',)):return False
                end=F(record['end']);dt=end-t
                if dt not in tuple(max_step/2**j for j in range(6)):return False
                ref,defect=ns62.renewal_recipe(state,degree,limit)
                if ns.initial(ref)!=state:return False
                if any(k==ns.ZERO or ns.dot(k,v) or
                       ref.get((tuple(-j for j in k),r,h,p))!=tuple((-1)**p*z for z in v)
                       for (k,r,h,p),v in ref.items()):return False
                interval=ns62.energy_matrix_interval(ns62.energy_matrix_coefficients(ref,defect,M),dt,M)
                expected=(ns62.triad_step(x,t,end,interval,q,M,N) if record['kind']=='triad_renewal'
                          else ns62.energy_matrix_step(x,t,end,interval,q,M,N))
                if expected is None:return False
                nxt,jump=ns62.renewal_endpoint(ref,dt,limit)
                carried=ns61.up(F(expected['endpoint'])+jump)
                expected.update(jump=str(jump),next_bound=str(carried),reference_terms=len(ref),
                                residual_terms=len(defect),next_modes=len(nxt))
            if record!=expected:return False
            if not final:state,t,x=nxt,end,carried
        return True
    except (ValueError,TypeError,KeyError,ArithmeticError,IndexError,OverflowError):
        return False


def audit_continuous(task,cert):
    """Replay one all-time polynomial inequality, not a time schedule."""
    try:
        if set(cert)!={'method','task_sha256','degree','mode_limit','envelope','proof'}:return False
        if task.get('method')!='continuous_bootstrap' or cert['method']!=ns62.CONTINUOUS_VERSION:return False
        if cert['task_sha256']!=ns61.digest(task):return False
        degree,limit=cert['degree'],cert['mode_limit']
        if type(degree) is not int or type(limit) is not int or (degree,limit) not in ns62.CONTINUOUS_RECIPES:return False
        _,order,w=ns.parse(task)
        if order!=3:return False
        ref,defect=ns62.compact_recipe(w,degree,limit)
        if ns62.compact_at_one(ref)!=ns.initial(w):return False
        g,f=ns62.compact_envelopes(ref,defect,cert['envelope'])
        row=cert['proof']
        if type(row) is not dict:return False
        q=ns.rational(row['q'])
        expected=ns62.compact_certificate_row(g,f,q,row['shape_a'],row['shape_r'],row['split'],row['elevation'])
        return expected is not None and expected==row
    except (ValueError,TypeError,KeyError,ArithmeticError,IndexError,OverflowError):
        return False


def audit_rational(task,cert):
    """Rebuild rational numerator, denominator, full defect and global margin."""
    try:
        if set(cert)!={'method','task_sha256','degree','mode_limit','denominator_scale','envelope','proof'}:return False
        if task.get('method')!='rational_bootstrap' or cert['method']!=ns62.RATIONAL_VERSION:return False
        if cert['task_sha256']!=ns61.digest(task):return False
        degree,limit,c=cert['degree'],cert['mode_limit'],cert['denominator_scale']
        if any(type(v) is not int for v in (degree,limit,c)) or (degree,limit,c) not in ns62.RATIONAL_RECIPES:return False
        _,order,w=ns.parse(task)
        if order!=3:return False
        P,D,R=ns62.rational_recipe(w,degree,limit,c)
        if ns62.compact_at_one(P)!=ns.initial(w):return False
        if ns62.poly_eval(D,F(1))!=1 or min(ns62.bernstein(D,len(D)-1))<=0:return False
        g,f=ns62.compact_envelopes(P,R,cert['envelope'])
        row=cert['proof']
        if type(row) is not dict:return False
        q=ns.rational(row['q'])
        expected=ns62.rational_certificate_row(g,f,D,q,row['shape_a'],row['shape_c'],
                                              row['shape_r'],row['split'],row['elevation'])
        return expected is not None and expected==row
    except (ValueError,TypeError,KeyError,ArithmeticError,IndexError,OverflowError):
        return False


def audit_optimized(task,cert):
    """Replay the rational candidate and global inequality, not the optimizer."""
    try:
        if set(cert)!={'method','task_sha256','degree','mode_limit','denominator_scale','coefficients','envelope','proof'}:return False
        if task.get('method')!='optimized_bootstrap' or cert['method']!=ns62.OPTIMIZED_VERSION:return False
        if cert['task_sha256']!=ns61.digest(task):return False
        _,order,w=ns.parse(task)
        if order!=3:return False
        P,D,R=ns62.optimized_recipe(w,cert['degree'],cert['mode_limit'],cert['denominator_scale'],cert['coefficients'])
        if ns62.compact_at_one(P)!=ns.initial(w):return False
        if ns62.poly_eval(D,F(1))!=1 or min(ns62.bernstein(D,len(D)-1))<=0:return False
        g,f=ns62.compact_envelopes(P,R,cert['envelope'])
        row=cert['proof']
        if type(row) is not dict:return False
        q=ns.rational(row['q'])
        expected=ns62.rational_certificate_row(g,f,D,q,row['shape_a'],row['shape_c'],
                                              row['shape_r'],row['split'],row['elevation'])
        return expected is not None and expected==row
    except (ValueError,TypeError,KeyError,ArithmeticError,IndexError,OverflowError):
        return False

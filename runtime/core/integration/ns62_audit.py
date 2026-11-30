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

#!/usr/bin/env python3
"""Direct module regression; not a full dispatcher or CI test."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import sys
import time

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--core',type=Path,required=True)
a=p.parse_args()
sys.dont_write_bytecode=True
sys.path.insert(0,str(a.core.resolve()))
from integration import ns_fourier as ns, ns_reconstruction as nr, ns60

def mode(k,v):return dict(k=k,wave='sin',amplitude=v)
def family(j,order):
    return dict(kind='navier_stokes',viscosity=1,max_order=order,modes=[mode([1,0,0],[0,2,0]),mode([0,0,j],[8,0,0]),mode([0,1,j],[8,0,0]),mode([1,0,j],[0,8,0])])
def digest(t):return sha256(json.dumps(t,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def run(t,seconds=35):
    end=time.monotonic()+seconds
    def check():
        if time.monotonic()>=end:raise TimeoutError()
    return nr.search(t,digest(t),check)

old=family(16,2);c0,r0=run(old)
assert c0 and nr.verify(old,c0)
assert c0['ratio_upper_ppm']==929629
new=family(16,3);c,r=run(new)
assert c and nr.verify(new,c)
assert c['ratio_upper_ppm']==658563 and c['gamma']=='0'
assert r['third_skipped_after_pass']
assert not nr.verify(new,dict(c,ratio_upper_ppm=c['ratio_upper_ppm']-1))
assert not nr.verify(old,c)
assert not nr.verify(new,dict(c,gamma='5/4'))
assert not nr.verify(new,dict(c,majorant='untrusted'))
assert not nr.verify(new,dict(c,third_variant='full'))
small=dict(kind='navier_stokes',viscosity=1,max_order=3,modes=[mode([1,0,0],[0,'1/10',0]),mode([0,1,0],[0,0,'1/10']),mode([0,0,1],['1/10',0,0])])
_,_,w=ns.parse(small);ref=ns60.recipe(w,F(1),F(1),F(1),'full');q=F(1,4)
value=ns.ratio_bound(*ns60.majorants(ref,ns60.direct_defect(ref)),q)
cert=dict(task_sha256=digest(small),status=ns.CERTIFICATE_CLAIM,alpha='1',beta='1',gamma='1',third_variant='full',majorant='vector_abel',cap=str(q),ratio_upper_ppm=ns60.ceil(value*ns60.PPM))
assert nr.verify(small,cert)
assert not nr.verify(small,dict(cert,ratio_upper_ppm=0))
assert not nr.verify(small,dict(cert,gamma='5/4'))
assert ns60.sqrt_upper(F(2))**2>=2
print(json.dumps({'legacy_ppm':c0['ratio_upper_ppm'],'ns60_ppm':c['ratio_upper_ppm'],'third_fixture_terms':len(ref),'third_fixture_ppm':cert['ratio_upper_ppm'],'result':'PASS','scope':'direct module regression only'},indent=2))

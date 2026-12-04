#!/usr/bin/env python3
"""Exact cross-language parity against the existing Python CORE implementation."""
from fractions import Fraction as F
from pathlib import Path
import random
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"runtime/core"))
sys.path.insert(0,str(ROOT/"native_core"))
from integration import ns_fourier as ns
from adapter import NativeFourier
native=NativeFourier(sys.argv[1])
def mode(k,a,w="sin"):return dict(k=k,amplitude=a,wave=w)
cases=[[],[mode([1,0,0],[0,1,0])],
       [mode([1,0,0],[0,2,0]),mode([0,0,16],[8,0,0]),mode([0,1,16],[8,0,0]),mode([1,0,16],[0,8,0]),mode([0,1,1],["1/8",0,0],"cos")]]
rng=random.Random(9127)
for _ in range(30):
    modes=[]
    for i in range(1,4):
        k=[i,rng.randint(-3,3),rng.randint(-3,3)]
        a=[str(F(-k[1],i)),1,0]
        modes.append(mode(k,a,rng.choice(["sin","cos"])))
    cases.append(modes)
n=0
for modes in cases:
    task=dict(kind="navier_stokes",viscosity="2/3",modes=modes)
    _,_,w=ns.parse(task)
    q=ns.nonlinear(w,w)
    assert native.nonlinear(w,w)==q
    d=ns.duhamel(q)
    assert native.duhamel(q)==d
    assert native.heat(d)==ns.heat(d)
    assert native.nonlinear(w,d)==ns.nonlinear(w,d)
    n+=4
# Explicit resonant integral: delta=0, higher polynomial power.
f={((1,0,0),1,2,0):(F(0),F(2,3),F(0))}
assert native.duhamel(f)==ns.duhamel(f)
assert native.heat(f)==ns.heat(f)
print(f"PASS: {n+2} exact Python/C++ comparisons; no NHC proof issued.")

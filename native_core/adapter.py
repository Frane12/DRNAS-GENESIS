"""Strict typed adapter for the C++ Fourier worker. No shell and no proof claims."""
from fractions import Fraction
from pathlib import Path
import subprocess

PROTOCOL="DRNAS-FOURIER-1"
OPS={"nonlinear":2,"heat":1,"duhamel":1}
def serialize(field):
    if len(field)>20000:raise ValueError("field term budget")
    lines=[str(len(field))]
    for (k,r,h,p),v in sorted(field.items()):
        lines.append(" ".join(map(str,(*k,r,h,p,*map(Fraction,v)))))
    return "\n".join(lines)+"\n"

class NativeFourier:
    def __init__(self,binary):
        self.binary=Path(binary).resolve(strict=True)
        if not self.binary.is_file():raise ValueError("native executable required")
    def call(self,op,*fields,seconds=20):
        if OPS.get(op)!=len(fields):raise ValueError("unregistered operation or arity")
        request=PROTOCOL+" "+op+"\n"+"".join(map(serialize,fields))
        if len(request.encode())>16_000_000:raise ValueError("native input limit")
        p=subprocess.run([str(self.binary)],input=request,text=True,capture_output=True,timeout=seconds)
        if p.returncode:raise RuntimeError("C++ worker rejected: "+p.stderr[:1000])
        if len(p.stdout)>32_000_000:raise ValueError("native response limit")
        lines=p.stdout.splitlines();header=lines[0].split()
        if len(header)!=3 or header[:2]!=[PROTOCOL,"OK"] or int(header[2])!=len(lines)-1:
            raise ValueError("native response framing")
        result={}
        for line in lines[1:]:
            s=line.split()
            if len(s)!=9:raise ValueError("native row")
            k=tuple(map(int,s[:3]));r,h,phase=map(int,s[3:6])
            v=tuple(map(Fraction,s[6:]))
            key=(k,r,h,phase)
            if key in result or not any(k) or r<=0 or h<0 or phase not in (0,1) or not any(v):
                raise ValueError("invalid native term")
            result[key]=v
        return result
    def nonlinear(self,a,b,seconds=20):return self.call("nonlinear",a,b,seconds=seconds)
    def heat(self,a,seconds=20):return self.call("heat",a,seconds=seconds)
    def duhamel(self,a,seconds=20):return self.call("duhamel",a,seconds=seconds)

"""K06. Finite real PV integrals and on-shell HEPfit one-loop combination (GPL-3.0-or-later)."""
from pathlib import Path
import math,re,hashlib
from functools import lru_cache
from scipy.integrate import quad
from math import pi,log,sqrt
src=(Path(__file__).parent/'upstream/EWSMOneLoopEW.cpp').read_bytes()
assert hashlib.sha256(src).hexdigest()=='3e5b03751cc33af5d975a7b0e5480d55d0646ac9c554e5131425d92bbf786acd'
def expressions(boson):
    segment=src.decode().split('gslpp::complex EWSMOneLoopEW'+'::Sigmabar'+boson+boson+'_bos(')[1].split('return Sigma;')[0]
    return [compile(' '.join(s.split()),'<pinned HEPfit formula>','eval') for s in re.findall(r'Sigma = (Mw2 \* .*?);',segment,re.S)]
exprW,exprZ=expressions('W'),expressions('Z')

@lru_cache(None)
def pv(kind,mu,s,a,b):
    """a and b are mass squares. D=x*b+(1-x)*a-x*(1-x)*s."""
    roots=[]
    if s>0:
        disc=(s-a-b)**2-4*a*b
        if disc>=0:
            r=(a+s-b+sqrt(disc))/(2*s)
            if r: roots=[r,a/(s*r)]
            else:roots=[0.]
    def integrand(x):
        if s and len(roots)==2:d=s*(x-roots[0])*(x-roots[1])
        else:d=(1-x)*a+x*b-x*(1-x)*s
        if kind=='Bp':return x*(1-x)/d
        if not d:return 0.
        L=log(abs(d)/mu**2)
        return {'B0':-L,'B1':x*L,'Bf':2*x*(1-x)*L}[kind]
    pts=sorted(set(r for r in roots if 0<r<1))
    return quad(integrand,0,1,points=pts,epsabs=3e-12,epsrel=1e-11,limit=200)[0]

def coefficients(W,Z,H,leps,quarks,mu=None):
    mu=Z if mu is None else mu
    Mw2,Mz2,mh2=W*W,Z*Z,H*H
    cW2=Mw2/Mz2;sW2=1-cW2;cW4=cW2**2;rw=mh2/Mw2
    def bos(s,which):
        env=dict(Mw2=Mw2,Mz2=Mz2,mh2=mh2,cW2=cW2,sW2=sW2,cW4=cW4,rw=rw,s=s,pow=pow)
        for lb,v in [('Mw2',Mw2),('Mz2',Mz2),('mh2',mh2)]:
            env['A0_'+lb]=v*(log(v/mu**2)-1)
        for u,v,a,b in [('Mz2','Mw2',Mz2,Mw2),('0','Mw2',0,Mw2),('mh2','Mw2',mh2,Mw2),('Mw2','Mw2',Mw2,Mw2),('mh2','Mz2',mh2,Mz2)]:
            env['B0_s_'+u+'_'+v]=pv('B0',mu,s,a,b)
            if s==0 and a>0:env['B0p_s_'+u+'_'+v]=pv('Bp',mu,s,a,b)
        if s:env.update(RW=Mw2/s,RW2=(Mw2/s)**2,RW3=(Mw2/s)**3)
        return eval((exprW[int(s!=0)] if which=='W' else exprZ[0]),{'__builtins__':{}},env)
    def ferm(s,isw):
        total=0
        for masses,charges,col in [(leps,[0,-1],1),(quarks,[2/3,-1/3],3)]:
            for gen in range(3):
                a,b=[m**2 for m in masses[2*gen:2*gen+2]]
                if isw:
                    total+=col*(b*pv('B1',mu,s,a,b)+a*pv('B1',mu,s,b,a)-(s*pv('Bf',mu,s,b,a) if s else 0))
                else:
                    for m2,q,t in [(a,charges[0],.5),(b,charges[1],-.5)]:
                        total-=col*(((t-2*q*sW2)**2+t*t)*s*pv('Bf',mu,s,m2,m2)+2*t*t*m2*pv('B0',mu,s,m2,m2))
        return total
    w0=bos(0,'W')+ferm(0,True);ww=bos(Mw2,'W')+ferm(Mw2,True);zz=bos(Mz2,'Z')+ferm(Mz2,False)
    rho=-(ww-zz)/Mw2/(4*pi*sW2)
    ph=0
    for masses,charges,col in [(leps,[0,-1],1),(quarks,[2/3,-1/3],3)]:
        for i,m in enumerate(masses):
            if charges[i%2]:
                s=0 if masses is quarks and i==4 else Mz2
                ph-=4*col*charges[i%2]**2*pv('Bf',mu,s,m*m,m*m)
    rem=(-2*sW2/3+sW2*ph+(w0-ww)/Mw2+(4-25*cW2/4+3*cW4/4+9*cW2/(4*sW2))*log(cW2)+5.5-5*cW2*(1+cW2)/8)/(4*pi*sW2)
    return rho,rem

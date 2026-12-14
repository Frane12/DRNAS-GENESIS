"""Combine the original norm barrier and a signed mixed-term square barrier."""
from gram import F,rt,up
from focus import shift,CG,advance,radii

def trial(B,z,nu,R):
    dt=z['dt']
    theta=dt*(CG*z['g']+shift(R,nu))
    if theta>2:return None
    y,yp=advance(B,theta,dt*(z['H']*z['A']+z['r1']))
    sq,sp=advance(B*B,2*theta,2*dt*(z['m']*z['A']**2+z['r1']*R))
    end=min(y,rt(sq));peak=max(B,end)
    return end,peak,theta,'norm' if y<=rt(sq) else 'square'

def barrier(B,z,nu):
    dt=z['dt']
    start=up(B+dt*z['r1'])
    eps=F(1,10**18)
    best=None
    for ratio in (F(1001,1000),F(101,100),F(103,100),F(105,100),F(108,100),F(9,8),
                  F(23,20),F(6,5),F(5,4),F(13,10),F(7,5),F(3,2),F(7,4),F(2),F(3),F(4),F(8)):
        R=up(start*ratio+eps)
        test=trial(B,z,nu,R)
        if test is None:break
        end,peak,theta,mode=test
        if peak<R:
            best=R,end,peak,theta,mode
            break
    if best is None:return None
    for _ in range(4):
        R=up(best[2]+eps)
        if R>=best[0]:break
        end,peak,theta,mode=trial(B,z,nu,R)
        if peak>=R or end>best[1]:break
        best=R,end,peak,theta,mode
    return best

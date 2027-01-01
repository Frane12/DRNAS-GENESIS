from ab_local_eval import *
pts=[(.5,.2),(1.,.95),(5.,.01),(5.,.99),(10.,.15),(15.,.8),(20.,.25),(20.,.98),(30.,.08),(30.,.98),(42.,.0001),(42.,.08),(42.,.16),(42.,.23),(42.,.5),(42.,.98),(42.,.9999),(60.,.5),(100.,.3),(200.,.65),(1000.,.05),(1000.,.98),(10000.,.1),(10000.,.98)]
phases=np.arange(24)*2*np.pi/omega/24
phi=np.arange(38)*2*np.pi/m/38
result=evaluate(pts,phases,phi);json.dump(result,open('ab_local_extended.json','w'),indent=2)

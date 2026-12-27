import csv,math,json,sys
def compute(path):
    with open(path,newline='') as f:
        required=('N','nu','k','t','energy_mean','enstrophy_mean','Y','Ydot','Pdot_mac','Ddot','stretch2','pressure_signed','visc_omega','visc_strain','R_mac')
        rows=[{k:float(x[k]) for k in required if x.get(k) not in (None,'')} for x in csv.DictReader(f)]
    rows=[r for r in rows if r.get('N')==256 and r.get('nu')==.001 and r.get('k',1e9)<=1710]
    z0=rows[0]['enstrophy_mean'];e0=rows[0]['energy_mean'];M=z0;J=J_full=J_time=J_fd=energy=0.;out=[]
    prev=rows[0]
    def rate(x):return max(x['Y'],0)**2/(8*x['enstrophy_mean']**3)
    for x in rows:
        dt=x['t']-prev['t'];z=x['enstrophy_mean'];zp=prev['enstrophy_mean']
        adv=dt>0 and z>M and z>zp
        if dt>0:
            J_full+=dt*(rate(x)+rate(prev))/2
            energy+=x['nu']*dt*(zp+z)
            if adv:
                theta=max(0.,min(1.,(M-zp)/(z-zp)))
                hh=prev['Y']+(x['Y']-prev['Y'])*theta
                J+=math.log(z/M)*(max(hh,0)/(8*M*M)+max(x['Y'],0)/(8*z*z))/2
                J_time+=(1-theta)*dt*(max(hh,0)**2/(8*M**3)+rate(x))/2
                Mdot=2*(z-zp)/dt
                J_fd+=Mdot/8*(1/(2*M)**2-1/(2*z)**2)
                M=z
        L=math.log(M/z0);F=x['Y']/(8*z*z);C=J/(1+L*L)
        out.append(dict(t=x['t'],Zratio=z/z0,Mratio=M/z0,L=L,C=C,J_r=J,J_time=J_time,J_fd=J_fd,J_full=J_full,F=F,conditional_C_L=(F-2*L*C)/(1+L*L) if adv and x['Y']>0 else None,energy_loss=e0-x['energy_mean'],energy_quad=energy))
        prev=x
    def split(x):
        rr=x['Pdot_mac']-x['stretch2']-x['pressure_signed']-x['visc_omega']-x['visc_strain']
        return dict(strain=x['stretch2'],pressure=x['pressure_signed'],visc=x['visc_omega']+x['visc_strain'],minusDdot=-x['Ddot'],R_center=rr-x['R_mac'],R_mac=x['R_mac'],Hprime=x['Ydot'])
    def kernel(target):
        terms={k:0. for k in split(rows[0])};secant=0.
        for i in range(1,len(rows)):
            x,y=rows[i-1:i+1]
            if y['t']>target['t']+1e-12:break
            dt=y['t']-x['t']
            if dt<=0:continue
            u,v=out[i-1:i+1]
            def weight(r):
                return (1-math.exp(-2*(target['L']-r['L'])))/(16*(z0*r['Mratio'])**2)
            a,b=weight(u),weight(v);s,t=split(x),split(y)
            for k in terms:terms[k]+=dt*(a*s[k]*(x['Y']>0)+b*t[k]*(y['Y']>0))/2
            secant+=(max(y['Y'],0)-max(x['Y'],0))*(a+b)/2
        return dict(t=target['t'],L=target['L'],J_r=target['J_r'],terms=terms,secant=secant)
    cmax=max(out,key=lambda a:a['C']);peak=max(out,key=lambda a:a['Zratio']);end=out[-1]
    return dict(rows=len(rows),Cmax=cmax,peak=peak,end=end,Cdrop=1-peak['C']/cmax['C'],record_share=end['J_r']/end['J_full'],kernel=[kernel(cmax),kernel(peak),kernel(end)])
if __name__=='__main__':print(json.dumps(compute(sys.argv[1]),indent=2))

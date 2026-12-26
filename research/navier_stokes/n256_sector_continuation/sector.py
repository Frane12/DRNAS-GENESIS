"""N256 companion readout: one field, signed q-sector and smoothed material boundary.
No extra integration or dissipation reserve. Polynomial pairings on 4K+2;
indicator and finite-width layer are quadrature *estimates*.
"""
import numpy as np
from fourier import Grid,avg,dot

def embed(h,n,K,m):
    q=np.zeros((3,m,m,m//2+1),complex)
    for x,X in [(slice(0,K+1),slice(0,K+1)),(slice(n-K,n),slice(m-K,m))]:
        for y,Y in [(slice(0,K+1),slice(0,K+1)),(slice(n-K,n),slice(m-K,m))]:
            q[:,X,Y,:K+1]=h[:,x,y,:K+1]*(m/n)**3
    return q

def sectors(g,h,e,z,p,d,t,lam=1.):
    n,K,nu=g.n,g.K,g.nu
    m=4*K+2
    b=Grid(m,nu,K)
    qh=embed(h,n,K,m)
    wh=b.curl(qh)
    u=b.inv(qh); w=b.inv(wh)
    r2=dot(w,w); uw=dot(u,w); beta=np.divide(uw,r2,out=np.zeros_like(uw),where=r2>0)
    # q defined on omega != 0; include exact zeros in A, never differentiate q there.
    s2=dot(u,u)
    chi=(s2*r2-uw*uw-lam*z*r2)/(z*z) # polynomial sign function, normalized only by global Z^2
    q=np.divide(np.maximum(s2*r2-uw*uw,0.),z*r2,out=np.zeros_like(r2),where=r2>0)
    high=chi>0.
    H=p-d; d0=2*nu*z*z/e
    local=np.zeros_like(q); HBu=0.; PB=0.; DB=0.
    vheat=np.zeros_like(q); chi_vheat=np.zeros_like(q)
    for i in range(3):
        j=(i+1)%3; k=(i+2)%3
        c=b.inv(b.k2*qh[i])
        wi=c-z/e*u[i]
        Li=u[j]*w[k]-u[k]*w[j]
        lp=Li*wi; wd=nu*wi*wi
        PB+=avg(lp*high); DB+=avg(wd*high)
        local+=lp-wd
        vheat+=(u[i]-beta*w[i])*c
        chi_vheat+=(r2*u[i]-uw*w[i])*c
        del c,wi,Li,lp,wd
    HB=PB-DB
    HA=avg(local)-HB
    defect=HA+HB-d0-H
    assert abs(defect)<1e-8*max(1.,abs(H),abs(p),abs(d)),defect
    out=dict(t=t,pad=m,lambda_=lam,E=e,Z=z,P=p,D=d,H=H,d0=d0,
             q_max=float(q.max()),B_volume_fraction=avg(high),B_enstrophy_fraction=avg(r2*high)/(2*z),
             P_B=PB,D_B_shifted=DB,H_A=HA,H_B=HB,H_B_minus_d0=HB-d0,
             B_action_rate=max(HB,0.)**2/z**3,
             complement_action_rate=max(HB-d0,0.)**2/z**3,
             action_rate=max(H,0.)**2/z**3,signed_balance_defect=defect,
             exact_omega_zero_fraction=avg(r2==0))
    # q_t(material) = 2/Z*(vperp dot material u - beta*vperp dot material omega) - q H/Z.
    # Pressure, stretch and heat use full unprojected continuum tangent on this native band-limited state.
    # To evaluate delta(q-lambda), do not divide in zero-vorticity points, and use three finite-width
    # triangular delta layers. q derivative may be sensitive to small nonzero omega; no coarea limit claimed.
    widths=(.08,.04,.02)
    def flux(term,name):
        assert np.isfinite(term).all(),name
        for eps in widths:
            key=str(int(100*eps)).zfill(2)
            wt=np.maximum(0.,1.-abs(q-lam)/eps)/eps
            wt[r2==0]=0.
            out['flux_'+name+'_eps'+key]=avg(local*wt*term)
            if name=='normalizer':
                support=wt>0
                out['layer_volume_eps'+key]=avg(support)
                out['layer_min_omega2_eps'+key]=float(r2[support].min()) if np.any(support) else 0.
                out['layer_abs_h_eps'+key]=avg(abs(local)*wt)
    # A polynomial level function avoids division by |omega| at degeneracies. One-sided layer,
    # derivative of cubic smoothstep on (0,eps); finite eps is not an interface certificate.
    def fluxchi(term,name):
        assert np.isfinite(term).all(),name
        for eps in widths:
            key=str(int(100*eps)).zfill(2)
            x=np.clip(chi/eps,0.,1.); wt=6*x*(1-x)/eps
            out['chi_flux_'+name+'_eps'+key]=avg(local*wt*term)
            if name=='normalizer':
                support=wt>0
                out['chi_layer_volume_eps'+key]=avg(support)
                out['chi_smooth_H_B_eps'+key]=avg(local*x*x*(3-2*x))
    flux(-q*H/z,'normalizer')
    fluxchi(-lam*H*r2/z**2-2*H*chi/z,'normalizer')
    flux(-2*nu*vheat/z,'velocity_heat')
    fluxchi(-2*nu*chi_vheat/z**2,'velocity_heat')
    del vheat,chi_vheat
    # Pressure source tr((grad u)^2) and stretching (omega dot grad)u;
    # scalar streaming avoids a nine-component padded velocity-gradient array.
    ps=np.zeros_like(q); stretch=np.zeros_like(q); chi_stretch=np.zeros_like(q)
    for j,kj in enumerate(b.k):
        V=b.inv(1j*kj*qh)
        ps+=V[j]*V[j]
        for i in range(j):
            ps+=2*V[i]*b.inv(1j*b.k[i]*qh[j])
        for i in range(3):
            stretch+=(u[i]-beta*w[i])*V[i]*w[j]
            chi_stretch+=((s2-lam*z)*w[i]-uw*u[i])*V[i]*w[j]
        del V
    flux(-2*beta*stretch/z,'stretch')
    fluxchi(2*chi_stretch/z**2,'stretch')
    del stretch,chi_stretch
    ph=b.f(ps)*b.inv2
    del ps
    pu=np.zeros_like(q); chi_pu=np.zeros_like(q)
    for i,ki in enumerate(b.k):
        gp=b.inv(1j*ki*ph)
        pu+=(u[i]-beta*w[i])*gp
        chi_pu+=(r2*u[i]-uw*w[i])*gp
        del gp
    flux(-2*pu/z,'pressure')
    fluxchi(-2*chi_pu/z**2,'pressure')
    del pu,chi_pu,ph
    ow=np.zeros_like(q); chi_ow=np.zeros_like(q)
    for i in range(3):
        dw=b.inv(-b.k2*wh[i])
        ow+=(u[i]-beta*w[i])*dw
        chi_ow+=((s2-lam*z)*w[i]-uw*u[i])*dw
        del dw
    flux(-2*nu*beta*ow/z,'orientation_heat')
    fluxchi(2*nu*chi_ow/z**2,'orientation_heat')
    del ow,chi_ow
    for eps in widths:
        key=str(int(100*eps)).zfill(2)
        out['flux_total_eps'+key]=sum(out['flux_'+k+'_eps'+key] for k in ('normalizer','velocity_heat','stretch','pressure','orientation_heat'))
        out['chi_flux_total_eps'+key]=sum(out['chi_flux_'+k+'_eps'+key] for k in ('normalizer','velocity_heat','stretch','pressure','orientation_heat'))
    return out

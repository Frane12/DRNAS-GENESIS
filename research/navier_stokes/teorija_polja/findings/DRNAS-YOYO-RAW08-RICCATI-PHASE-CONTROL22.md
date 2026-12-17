# DRNAS YO-YO — radial Riccati phase control 22
17 Dec 2026. Targeted continuation of ALIGNMENT-TORQUE21 (59cf93ce769cb451e1500eb452e5d5e8ee1fdd5c). New adverse phase fixture, not a repeat of prior same-sign alignment control. No new full 3D DNS, native CORE NOT_RUN.

## Exact on smooth R3 prefix
On a=|U|>0, retain p=(U,N)/a², q=|N|/a, g=(U,fhat)/a², and torque That from 21. Real inner products. Then
    p'+p²=q_perp²+R_t,
    q_perp²=q²-p²>=0,
    R_t=(U,That)/a²+(fhat,N)/a²-2pg.
The negative feedback cannot be estimated alone. On a completed p>gamma excursion [s,t] with a>0, p(s)=p(t)=gamma>0, fixed gamma (e.g. nu(r²-K²) for the effective RAW08 radial work), exact integration gives
    integral_s^t (q_perp²+R_t) = integral_s^t p² >= gamma²(t-s).
For unfinished excursions add p(t)-p(s) on RHS. This is necessary torque action, not an upper lifetime bound; no global summability of these ratios across modes or a->0 follows. For actual amplitude growth the threshold is p+g>nu r², not the RAW08 effective threshold. At a=0 p undefined, use continuous weighted work W (U,N). Do not count ratio divergence as singularity or physical renewal. Units: p,g,q,gamma 1/time; R_t 1/time². No extra dissipation.

## Exact full NS periodic phase counterexample
On normalized (2pi)^3 take u=(2 exp(-t/4) sin y,0,Re(exp(3ix) sum_j c_j(t) exp(ijy))), nu=1/4. Constant pressure, div u=0, full vertical equation is linear advection-diffusion in this invariant NS class, not an arbitrary imposed forcing. Real c_j satisfy
    c'_j=-(9+j²)c_j/4+3 exp(-t/4)(c_{j+1}-c_{j-1}).
Take c_0=c_1=1,c_2=M=+10 or -10, others zero. K=2,Q<=1/2, f=0 since all nonzero modes are retained by the near cut; the actual background sine mode has radius 1. This is a fixed finite K control, not a claim about the asymptotic Q(K) choice or R3.
Both data have identical modal magnitudes, E0=26.5, Y0=661.5 (normalized means), viscosity, and target p(0)=3, q=3, c=1, c'_0=3/4. At j=0 let gamma(t)=3 exp(-t/4). N coefficient is gamma(c_1-c_-1); exact quotient yields
    p'(0)= -2nu gamma(0)+gamma(0)^2(M-3)
           =61.5 for +10 and -118.5 for -10.
Rational arithmetic checked + case c'_1=49/2, c'_-1=3, N'=255/4, p'=123/2. Same q_perp=0 at this mode; the signed torque is p'+p², 70.5 or -109.5. Thus initial phase of another mode decides whether the negative feedback is exceeded. This refutes a pointwise monotone p or phase-insensitive closure, not fixed-data cumulative contraction or regularity. At p=3 the selected mode amplitude grows (3>9/4) in both cases initially.

## Executed reduced Fourier time evolution (local, T3)
Integrated each sign to t=.8 using scipy DOP853, rtol=2e-12, atol=2e-14, j=-J..J with zero boundary outside truncation. Independent J16->24 at maxstep .01, then maxstep .005 at J24. First positive-amplitude growth interval ends at first c'_0=0 (before any c_0 zero); sampled brackets at .0001 and Brent refinement. For +10: t_peak=.307724560890693, c0_peak=1.803616174813952; p first peak .0866195628029191, p_peak=5.349585417441047. For -10: t_peak=.00651949252693167, c0_peak=1.002424305961008. Both first-growth durations differ by factor about 47.2 despite same initial E,Y,p. For - case c0 later crosses zero, so p must not be interpreted there as physical blowup. All six refinements agree on first peak times to 2e-16 at displayed precision (not validated interval error). Truncation variation changes only floating rounding here; no full 3D grid convergence asserted. Exact Galerkin skew transport conserves vertical energy in inviscid part. Integrated E'+nu Y=0 with Simpson 8001 samples on [0,.8]; maximum absolute balance defect 3.91e-14 across six, not a rigorous continuous error bound. Actual calculations in local Python, not Actions.
Reproduction:
    import numpy as np
    from scipy.integrate import solve_ivp,simpson
    from scipy.optimize import brentq
    for M in (10,-10):
      for J,dt in ((16,.01),(24,.01),(24,.005)):
        j=np.arange(-J,J+1); x=np.zeros(2*J+1); x[J:J+3]=[1,1,M]
        def rhs(t,c):
          return -(9+j*j)*c/4+3*np.exp(-t/4)*(np.r_[c[1:],0]-np.r_[0,c[:-1]])
        sol=solve_ivp(rhs,[0,.8],x,method='DOP853',rtol=2e-12,atol=2e-14,max_step=dt,dense_output=True)
        ts=np.linspace(0,.8,8001); cs=sol.sol(ts)
        d=np.array([rhs(t,c)[J] for t,c in zip(ts,cs.T)])
        i=np.flatnonzero(d[:-1]*d[1:]<0)[0]
        peak=brentq(lambda t:rhs(t,sol.sol(t))[J],ts[i],ts[i+1],xtol=1e-14)
        E=np.sum(cs*cs,axis=0)/4+np.exp(-ts/2)
        Y=np.sum((9+j[:,None]**2)*cs*cs,axis=0)/2+2*np.exp(-ts/2)
        print(M,J,dt,peak,sol.sol(peak)[J],abs(E[-1]-E[0]+simpson(Y,x=ts)/4))
The exact invariant class is a non-general periodic example; no universal oscillator law or R3 conclusion. Phase alone may be materially important through coupled radial source, not direct dissipation. No new archive audit or workflow dispatch requested in this focused derivation; no proof ledger or schedule changes. Next: bound actual energy-weighted torque/renewal without dividing by small modal amplitudes on full late-record windows. R3 OPEN.

# 16.12.2026 10:30 CET — signed longitudinal increments for existing high-only P0

Base main 8aaa2eb3a2aa095b3827fae0d823e34b109540fe, orchestration 6.51R (e16dd837e7cfdf8b9fa54eaead3b5f20b0f8084a, 810343549e2882c610b38ca5db6287ed09ea7510). Previous mask ledger 3e9635f376b0f40564787679803758b85140fa08. Original CHECKPOINT37 run 49744630872: 96 job 153241302896 failure already audited; 128 job 153241302944 still running; artifact 16972649403 already audited by orchestra. Recovery96 run 49753901034 job 153271810788 still executing recovery script, no artifacts. No new physical trajectory, no new job dispatch, no repeated smoke replay. Repo-wide exhaustive Actions listing unavailable.

## Exact real-space bridge for the same conditional shell criterion

On smooth decaying incompressible R³ NS prefixes, fix alpha in (1,2), K>0, a_j=(1-2^(-alpha))2^(-alpha j), ell_j=2^j/K, j>=0. Let G_ell(r)=(4 pi ell²)^(-3/2) exp(-|r|²/(4 ell²)), G_K=sum a_j G_ell_j; its convolution multiplier is g_K(xi)=sum a_j exp(-ell_j²|xi|²). Define v_K=1-g_K. This positive Gaussian mixture is a substitute weight, NOT a signed comparison with a sharp cutoff. With q=|xi|/K and c_alpha=(1-exp(-1))2^(-alpha), for 0<q<1 choose J=ceil(log2(1/q)). All j>=J give 1-exp(-4^j q²)>=1-exp(-1), and sum_{j>=J} a_j=2^(-alpha J)>=2^(-alpha)q^alpha. For q>=1 every term gives the same lower bound 1-exp(-1). Upper bound for q<1: use 1-exp(-x)<=min(x,1), split j<J and j>=J, sum the geometric series to get v_K<=C_alpha q^alpha. For q>=1 v_K<=1. Thus
    c_alpha min(1,q^alpha) <= v_K <= C_alpha min(1,q^alpha).
On shell K_i/2<=|xi|<K_i this gives v_K>=c_alpha 2^(-alpha) w_Ji at K=K_J. Consequently the nonnegative dissipation D^g_K=rho_f nu int_s^T ||v_K^(1/2)(D) grad u||_2² dt has, at a hypothetical finite breakdown, liminf K_J D^g_K/(rho_f nu²)>=c_alpha 2^(-alpha) q_* by 6.51R. No comparison of signed fluxes has been used.

Set W^g_K=rho_f <u,v_K u>/2 and Phi^g_K=-rho_f <v_K u,(u.grad)u>. Exactly D^g_K=W^g_K(s)-W^g_K(T-)+int Phi^g_K. W^g_K(s) times K tends to zero for fixed smooth s by alpha>1 and H¹. For fixed K, Phi^g_K integrable since <u,(u.grad)u>=0 and ||grad(G_K*u)||_infty<=C K^(5/2)||u||_2; W^g_K(T-) exists and is nonnegative, not presumed zero. Thus the same necessary signed liminf with constant c_alpha 2^(-alpha) q_* holds for K int Phi^g_K/(rho_f nu²).

The fixed-M slow-factor removal in e16dd83 applies to this weight as well. Radial derivative in q is sum a_j 2*4^j*q*exp(-4^j*q²). For q<=1 split at J: j<J geometric sum is <=C q^(alpha-1); j>=J use 2x exp(-x²)<=1 and sum a_j 2^j <=C q^(alpha-1), since alpha>1. For q>=1 the latter bound on each term gives a constant. Hence K|v_K(eta+p)-v_K(eta)|<=C_alpha |p| min(1,((|eta|+M)/K)^(alpha-1)) for |p|<M (radial mean value along the segment). Also K v_K(eta)<=C_alpha |eta| min(1,(|eta|/K)^(alpha-1)). These are precisely the two bounds for the advected and advector estimates of e16dd83; test-factor bound follows from v_K<=C_alpha(|xi|/K)^alpha on fixed low support. Dominated convergence using int||grad u||_2²<infty gives vanishing normalized L¹ slow terms for each fixed M, not uniform in M. Let h=P_{|xi|>=M}u. The remaining Phi^g_hhh=rho_f <G_K*h,(h.grad)h> has the same necessary liminf.

Write delta_r h(x)=h(x+r)-h(x). Integration by parts and the evenness of G_K give the exact signed identity
    Phi^g_hhh = (rho_f/4) int_R³ int_R³ grad G_K(r) . delta_r h(x) |delta_r h(x)|² dx dr.
Proof: expand the cubic in a=h(x), b=h(x+r). Terms b|b|² and a|a|² vanish on integrating against grad G; b|a|² and a|b|² vanish by solenoidality and integration by parts. Of the cross terms, I=int grad G . a (a.b)=<G*h,(h.grad)h> by r then x integration by parts, and J=int grad G . b (a.b)=-I by r->-r, x->x+r. Remaining (-2J+2I)/4=I. These integrals are justified on smooth prefixes; at fixed K, ||grad G_K||_1<=C K and int_s^T ||h||_3³ dt<infty by energy, enstrophy and interpolation, so also up to finite T. The kernel is radially decreasing; write a_K(r)=-partial_|r| G_K(r)>=0. Thus
    Phi^g_hhh = -(rho_f/4) int a_K(r) (delta_r h . r/|r|) |delta_r h|² dx dr.
The high-only P0 is now expressed as an imbalance of compressive vs expansive longitudinal velocity increments, with a positive radial multiscale weight. In particular define Dminus(K,M)=K/(4 nu²) int_s^T int a_K(r) [-delta_r h . r/|r|]_+ |delta_r h|² dx dr dt, and Dplus analogously for positive increments. Then normalized signed Phi^g_hhh dose = Dminus-Dplus. A finite breakdown requires, for every fixed M,s,
    liminf_J (Dminus(K_J,M)-Dplus(K_J,M)) >= c_alpha 2^(-alpha) q_* > 0.
Sufficient continuation if the liminf is below this bound. This is a geometric reformulation of the same P0 with a possibly weaker threshold, not a proof of a new unconditional estimate. Dimensions: delta h velocity, grad G length^-4, Phi power with rho_f, K integral Phi/(rho_f nu²) dimensionless. Pressure does not appear separately because all spectral test fields are solenoidal; do not identify increment compression with pointwise pressure sign, or replace the signed balance by an unsigned absolute cube. Existing K/epsilon and record Abar route remains an alternative, not a second premise. The finite energy estimate ensures fixed-K integrability, but provides no small critical liminf as K->infty. No monotonicity of Q/volume assumed. R³ OPEN.

## Local controlled identity check, not a new DNS trajectory

On [0,2pi]^3, N16, use real trigonometric solenoidal field with positive modes (1,0,0):(0,1,1), (0,1,0):(2,0,1), (1,1,0):(i,-i,i), (0,0,2):(1,i,0) and conjugates. This is a new static algebraic control, not a simulated physical sample. Alpha=1.5, 40 terms of mixture, zero mode exactly one; periodic normalized mean kernel. Independent evaluation of Fourier pairing and direct cubic increment over all 4096 shifts, no evolution, no external formal verification.

K | Fourier | increment
---|---:|---:
1 | -0.9266209306541249 | -0.9266209306541247
2 | -0.9957905947115993 | -0.9957905947115993
4 | -0.5728246938836368 | -0.5728246938836363
8 | -0.2617251858797256 | -0.2617251858797236

Maximum absolute difference 1.9984014443252818e-15. Opposite field reverses both sides by cubic homogeneity, so no universal instantaneous sign; no trajectory or convergence claim. Because the field is bandlimited and integrands in the pairing are cubic, N16 resolves the products; this FP check is not an interval certificate. No new artifact ID. Reproduction:
```python
import numpy as np
N=16
k=np.rint(np.fft.fftfreq(N)*N)
K=np.array(np.meshgrid(k,k,k,indexing='ij'))
r=np.sqrt((K*K).sum(0))
u=np.zeros((3,N,N,N),complex)
for mode,a in [((1,0,0),[0,1,1]),((0,1,0),[2,0,1]),((1,1,0),[1j,-1j,1j]),((0,0,2),[1,1j,0])]:
    a=np.array(a)
    u[(slice(None),)+tuple(x%N for x in mode)]=a
    u[(slice(None),)+tuple(-x%N for x in mode)]=a.conj()
axes=(1,2,3)
inv=lambda a:np.fft.ifftn(a,axes=axes,norm='forward').real
f=inv(u)
adv=sum(f[j]*inv(1j*K[j]*u) for j in range(3))
alpha=1.5
B=np.zeros((3,N,N,N))
for i in np.ndindex(N,N,N):
    d=np.roll(f,tuple(-x for x in i),axis=axes)-f
    B[(slice(None),)+i]=np.mean(d*np.sum(d*d,axis=0),axis=axes)
for cut in (1,2,4,8):
    G=sum((1-2**(-alpha))*2**(-alpha*j)*np.exp(-(2**j*r/cut)**2) for j in range(40))
    G[0,0,0]=1
    dg=inv(1j*K*G)
    flux=np.mean(np.sum(inv(G*u)*adv,axis=0))
    inc=.25*np.mean(np.sum(dg*B,axis=0))
    assert abs(flux-inc)<1e-12
    print(cut,flux,inc,abs(flux-inc))
```
Next priority: on actual new retained 96/128 fields evaluate same-state full signed physical/projection and high-only terms, then use the positive kernel to distinguish signed longitudinal dose from unsigned intermittency. Four snapshots cannot give a certified record-time integral. Do not dispatch another evolution while both relevant jobs run. No claim of literature novelty (increment identity is a standard type of energy-transfer identity); new bridge within this ledger to the 6.51R weighted criterion.

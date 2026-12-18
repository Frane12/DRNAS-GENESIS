# P0 — SIGNED-BAND-CENTROID63 (18 Dec 2026)

Base HEAD fdc67d65fbc388db4858f65db3a5a38f2bd0943c. Canonical directive blob 1248f2428c3ffe663bddb564dea57701696b4743; read OBSTRUCTION62, #300/7791056260, RHYTHM53 and #416/7829828862, /7829877172. Different from pressure pair attribution and absolute HH increments: signed energy transfer into a fixed band need not increase that band's enstrophy or its gradient-scale concentration. No literature novelty or proof-memory admission.

## Exact fixed spectral band ledger
Smooth unforced incompressible NS on T3 or R3 regular prefix. Use volume mean on T3 for the example below, integrated norms on R3. Let H={|k|>=K}, e_k=|u_hat(k)|²/2, T_k=Re(conj(u_hat(k)) dot [-P_k Fourier(u dot grad u)]). On R3 use corresponding Plancherel densities and integrals. E_H=sum_H e_k, Z_H=sum_H |k|² e_k=||curl u_H||²/2, M4_H=sum_H |k|^4 e_k, T_E=sum_H T_k, T_Z=sum_H |k|² T_k. Then exactly
E_H'=T_E-2nu Z_H,
Z_H'=T_Z-2nu M4_H.
Pressure gradient is orthogonal to solenoidal Fourier velocity at every k. Pressure Hessian/traction in other ledgers is not zero, but must not be added as another source here.
For E_H>0, m=Z_H/E_H, w_k=e_k/E_H, ell_H=m^(-1/2),
m'=(T_Z-m T_E)/E_H - 2nu [sum_H w_k |k|^4 - m²].
The bracket is a nonnegative variance. This is a signed covariance-like transfer term (not an assumption of positive transfer weights). Thus ell_H need not shrink when E_H grows. Integrate exactly on the same trajectory, no moving cutoffs:
m(t)-m(s)=int_s^t [(T_Z-m T_E)/E_H - 2nu Var_w(|k|²)]dt.
At E_H=0 use stocks, not the quotient. Also log(E_H(t)/E_H(s))=int T_E/E_H dt - 2nu int m dt; this is a clock identity, not a prediction. Units m=L^-2, m'=L^-2 T^-1. H scale diagnostic is not material packet radius, not automatically RAW08 B_hi. A signed energy record constraint alone does not determine the centroid transfer. Need actual signed mode weights and same-trajectory enstrophy ledger, without double counting. No universal sign or continuation theorem.

## Exact adverse control with genuine three-coordinate dependence
T3 box [0,2pi]^3, dimensionless nu=1, fixed K=2. At initial time choose psi=80 cos x + cos(2y) - cos(x+2y), u=(-psi_y,psi_x,0)+(cos(3z),0,0). Divergence free, smooth, mean zero, depends nontrivially on all three coordinates. These are initial data for full NS, NOT a closed triad time model. Set A=80,B=1,C=-1, k=(1,0,0), p=(0,2,0), q=(1,2,0). From planar vorticity equation psi_dot coefficients of the advective part on these modes are BC,-AC,3AB/5 respectively. Energy rates of the three +/- mode pairs are ABC/2,-2ABC,3ABC/2, hence -40,+160,-120. Squared wavenumbers 1,4,5 yield zero total transfer of energy and of enstrophy on these occupied modes. Added +/- (0,0,3) has no resonant triad with occupied planar modes, so its initial transfer and its effect on initial occupied transfer vanish. This does not exclude subsequent 3D nonlinear evolution.
High-band initial E_H=5/2, Z_H=25/2, M4_H=135/2, m=5, variance=2. T_E=40, T_Z=40, 2nu Z_H=25, 2nu M4_H=135.
Therefore E_H'=+15, Z_H'=-95, m'=-68 (signed transfer -64, variance -4). All inequalities strict; by local smooth existence and continuity they hold on a nonzero initial interval of the SAME full unforced trajectory. No duration estimate, no assumed oscillation or monotone envelope. This refutes interpreting positive net high-band energy gain as necessary evidence of rising high-band enstrophy or decreasing spectral length. It does NOT disprove P0 RAW08 or an actual late-record criterion, nor imply R3 regularity. R3 identity valid with appropriate smooth finite-energy data; periodic control not finite-energy R3.

## Executed independent Fourier check (static, not DNS)
N=16,32,64 cubed, normalized Fourier coefficients; full advective term projected without truncating occupied products. Max occupied ledger discrepancy 1.14e-13, max absolute divergence Fourier coefficient 1.34e-14, max total nonlinear energy defect 9.95e-14. No dt convergence claimed (analytic continuity, no time integration). Reproduce with numpy:
```python
import numpy as np
for n in (16,32,64):
 g=np.arange(n)*2*np.pi/n
 x,y,z=np.meshgrid(g,g,g,indexing='ij')
 u=np.array([2*np.sin(2*y)-2*np.sin(x+2*y)+np.cos(3*z),-80*np.sin(x)+np.sin(x+2*y),np.zeros_like(x)])
 k=np.array(np.meshgrid(*(3*[np.fft.fftfreq(n,1/n)]),indexing='ij'))
 k2=(k*k).sum(axis=0); safe=np.where(k2==0,1,k2)
 h=np.fft.fftn(u,axes=(1,2,3))/n**3
 d=np.array([np.fft.ifftn(1j*k[j]*h,axes=(1,2,3)).real*n**3 for j in range(3)])
 adv=np.einsum('jxyz,jixyz->ixyz',u,d)
 b=-np.fft.fftn(adv,axes=(1,2,3))/n**3
 b-=k*((k*b).sum(axis=0)/safe)
 T=(h.conj()*b).real.sum(axis=0)
 s=(h.conj()*h).real.sum(axis=0); hi=k2>=4
 print(n,T[hi].sum(),(k2*T)[hi].sum(),(T-k2*s)[hi].sum(),(k2*(T-k2*s))[hi].sum())
```

## New evidence and operations
Re-read current main N128 finding (commit fdc67d65...): pressure-turn full tangent +.0100110946 at .198 to -.0200530168 at .204; N112 and N128 differences smaller than endpoint margins, linked local dt/2 diff 3.820e-8, no rigorous spatial enclosure. Actual Galerkin strain decreases but central omega increases. High band >=4 net work +5.00582721077, viscous .28060686916, stock .00746001960 -> 4.73268092404, return 9.37428438e-6. Across .192-.204 pair ledger residual 3.385012e-7. Existing N128 full-band work does not give T_Z, m' or signed HH spatial production; no new inference of their signs. N128 ZIP not remotely uploaded per finding, exact-title Library search no match, no raw modal replay in this cycle. RHYTHM53 new moving-boundary pressure receiver is distinct and remains open. Latest30 runs unchanged; active/queued queries zero. Rechecked actual priority runs 49648202110/49648784770/49649696068/49654108754/49660793690: 14/10/17/12/1 success and 54 unexpired artifact IDs; orchestra 50194620391 (3 success/1 skipped, 4 artifacts), continuation 50195476214 (1 success, 2 artifacts), same IDs from prior ledger. Metadata only, no duplicate byte/log replay. CLOCK #300 read; historic full inventory and matched-Re coverage incomplete. No verified uncovered native dispatch; CORE/NEMESIS/NHC NOT_RUN. No new DNS or duplicate campaign. Next: if actual N128 modal archive is accessible, evaluate T_Z and signed centroid transfer plus HH record dose on resolved trajectories; not another surrogate or repeated spatial split. Global R3 OPEN.

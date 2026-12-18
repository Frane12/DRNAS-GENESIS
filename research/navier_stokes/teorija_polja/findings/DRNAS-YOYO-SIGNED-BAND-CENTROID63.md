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


## 18 Dec 2026 — N112 archived signed weighted replay (follow-up to 63; research only)

Base b90af3faa306ae7619969ff903e78890b4ddb379. The previous 63 cycle had no modal archive; this cycle actually accessed the N112 ZIP locally, CRC OK, SHA256 fc06823c36879bf4198af5270e491f6a2559e973883e775bbd342f30459f8150, verified SHA256 of each of 16 stored modal members against its source manifest. Nine dt=.006 states (.120,.180,.186,.192,.198,.204,.210,.216,.240), seven linked dt=.003 states (.180 to .216 sampled .006 apart), .180 shared. Full physical integrals on T3 L=16, nu=.02. Fixed disjoint bands L=[0,2), M=[2,4), H=[4,infinity). No new trajectory, no new initial family, no N128 archive independently replayed. Prior pressure-turn and centroid adverse control retained.

Exact supplemental partition: for donor j and high receiver H,
  C_Hj = -< -Delta u_H, (u dot grad) u_j >,
  T_Z = sum_j C_Hj.
For j=H, incompressible integration by parts gives
  C_HH = -sum_{i,j,k} int partial_k u_H,i partial_k u_j partial_j u_H,i.
This is the weighted (k²) high-donor/high-receiver transfer with FULL advector u, not physical high-vorticity Biot–Savart HH of 62 nor critical linear weight. Its unweighted energy counterpart is zero (transport cancellation). Weighted C_Hj is NOT antisymmetric. Split the advector u=u_L+u_M+u_H only within C_HH to avoid double counting. T_Z total across all bands is the physical stretching integral int omega.S omega. Dimensions E_H=L^5/T², Z_H=L³/T², C_Hj=L³/T³, m=L^-2, m'=L^-2/T. These identities also hold on a smooth sufficiently decaying R3 prefix; this numerical example is not R3. Pressure traction and spectral energy transfer are not additive sources.

Computed from full rotational operator, cross-checked direct advective partitions, HH integration by parts, and global physical vorticity stretching. Retained strict cube m_index=37, 3*37<112, so periodic cubic quadrature is exact for retained polynomial (roundoff only). Hermitian normalized rFFT weights with physical volume 16³.

Coarse samples:
|t|E_H|Z_H|m|m'|C_HH|
|---|---:|---:|---:|---:|---:|
|.120|.99859063|19.04863237|19.07551681|5.06397771|13.54577053|
|.192|2.85477471|57.48824045|20.13757524|25.55571322|111.27316793|
|.198|3.05054608|61.91103953|20.29506784|26.90200039|125.19774845|
|.204|3.25534391|66.60397139|20.45988787|27.99303523|140.00336793|
|.216|3.69611586|76.89740980|20.80492409|29.31506662|172.26218577|
|.240|4.73268299|101.78646324|21.50713737|28.47362620|247.81046997|

All 16 stored nodes show E_H'>0, Z_H'>0, m'>0, C_HH>0. At .192 to .204 pressure support was weakening (existing pressure ledger); nevertheless m' and C_HH INCREASE. Gradient diagnostic ell_H=m^(-1/2) falls .79079638%, not universal spatial core radius. The local turn cannot be interpreted as general small-scale or global enstrophy damping: global Y' rises 3470.292 to 3758.370 here. At .198 C_H donors L/M/H=26.11209/661.77638/125.19775; at .204=16.12192/708.78441/140.00337. Within HH, advector L/M/H=.198:46.93239/75.11110/3.15426; .204:53.03926/83.50764/3.45647. At .240 low donor negative (-67.52461) despite net positive T_Z. Signs are sample diagnostics, not continuous certificates or record bounds. This is complementary to the exact adverse example in 63 with opposite centroid sign.

Sampled Simpson ledger (.192,.204), 3 nodes on each history (same quadrature spacing, not a quadrature-refinement comparison): coarse physical E loss 1.2540587241, E_H gain .4005692038, Z_H gain 9.1157309344, T_Z integral 9.7656832328, 2nu M4_H integral .6499557246, C_HH integral 1.5041350593 (part of T_Z, NOT extra energy); enstrophy residual 3.42624e-6, centroid residual -8.71429e-7; half-step Z residual 5.54729e-6. Broader .180-.216, 7 nodes: coarse/half E loss 3.7630057313/3.7630060729, E_H gain 1.2094085986/1.2094088098, Z_H gain 27.5361182105/27.5361254826, T_Z integral 29.5029384797/29.5029395583, viscous integral 1.9668297767/1.9668299558, C_HH dose 4.5547938556/4.5547945208, max Z residual 1.58802e-5, max m residual 2.48863e-6. No summing nested time intervals as distinct costs.

Max static absolute discrepancies (16 states): energy pair sum 1.99e-13, weighted 3.41e-13, HH integration by parts 4.27e-14, HH advector sum 2.85e-14, global stretching 2.274e-12, pair antisymmetry 2.175e-13. Existing high J matches 7.106e-15. Matched local dt/2 node max m difference 7.788e-7, m' difference 8.581e-7, C_HH difference 4.068e-5. No new spatial refinement; no independent NHC. Reproduction: [executed replay source](../evidence/YOYO-SIGNED-BAND-CENTROID63/replay_N112.py), run `python replay_N112.py DRNAS_P0_N112_tlak_obrat.zip results.json 16` (SciPy, NumPy; source ZIP required). Output JSON SHA256 956e20c9d342d7887c20622ebe5707c23e2f73583aee1f7d7ad171868cb34a74; local reproduction ZIP SHA256 3ea240e587b7af3e97d27065e1d6203897b7cfd4f52377ffea1a3960ea2cc37b CRC verified. Binary not uploaded. No new RAW08 windows, old 18 remain unverified, true continuum violations UNKNOWN.

Operations: 220 workflow files, last 30 runs, first 50 open PRs; zero in-progress/queued. PR433 open, run49502512752 both jobs success (152396287753,152396288236), artifact IDs 16861630328/16861370897 unexpired. Latest orchestration run IDs 50194620391 and 50195476214 unchanged. Both original 2.6 titles located by Library search, not full-text audited; EXIT63_PENDING still says partial import, historical prefix certificates and latest complete parent unavailable for verification. No new PDF, no native dispatch (connector has no dispatch action), no independent NHC. Keep P0 on actual recurrent signed work, not new equivalent bounds: select genuinely different compatible archived full trajectory; physical HH and late-record criterion still open, no new campaign. R3 OPEN.

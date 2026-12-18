# P0 — RAW08/CAPTURE10/BN-RECORD01: reconstruction from sharp-tail moments (74)
18 Dec 2026. Research checkpoint, no proof-memory admission. Main checked fc667144e83929248b097cab2d236460fb7c7a07; existing draft #441. Source PR #445 head 1e67576cbe13b6e86abac4e2543d118bc205c46d; run 50313963840 job 155199119609; artifact 17237035205 SHA256 24c2e05c279ee360412f3ff6202ded159d7dcb3baf161506a7b4932470815e77 verified against downloaded bytes; ZIP CRC passed. Other two matched N96 jobs were still running. No fresh simulation or native dispatch by this reviewer.

## Exact diagnostic adapter
On a smooth prefix or an actual Galerkin field, let x=|k|² and M_j(a)=sum_{|k|>=a} x^j dm(k), using integrals and physical normalization on R3 instead. For W=clip((x-K²)/(3K²),0,1),
    M_W,j=M_j(2K)+(M_(j+1)(K)-M_(j+1)(2K)-K²[M_j(K)-M_j(2K)])/(3K²).
Split at K and 2K; this identity is linear, also for signed work dm. Equality at both endpoints is harmless. No full-field reconstruction or extrapolation of missing tail moments. In CAPTURE10 scale_stream.jsonl, E and Z are M0,M1 for dm=|u_hat|²/2; Pi and PiZ are M0,M1 for signed nonlinear work; D and DZ are M0,M1 for viscous energy loss dm=nu*x*|u_hat|² (nu ALREADY INCLUDED). Apply the same formula to the three pairs to recover F,J_W,D_W^loss. B=F_(K/2), q=F/B, R=F-rho B, rho=1/16, lambda=(31/32)nu K². Signed source P_rho=J_W-rho J_B-D_W^loss+rho D_B^loss+lambda R. Exact memory = R(t)-exp(-lambda(t-s))R(s). Source: scale_budget.py blob 1003395c9a4090a4368ac62a7f7da8e2e13b0cd5, inclusive >= cutoffs. Available K=2 (B=total E for zero-mean T3 on 2pi torus) and K=4 (tails 2,4,8); other K not reconstructed. Units F,B energy, J,D,P_rho energy/time, memory energy, q dimensionless. Exclude relative ratios for B<=1e-10 E in numerical replay, not an analytical cutoff. Zero/near-empty stock does not imply singularity. For single-mode periodic shear q is constant on nonempty tail; no rho-to-r rise. No new bibliographic novelty claim.
Exact arithmetic check: 4 K values * 250 deterministic finite catalogs * positive/signed weights * 2 moments = 4000/4000 equalities using Python Fraction, direct sum versus tail reconstruction (seed 416). This checks algebra, not PDE certification.

## Same-path replay
TG amp2 seed17, nu=.005, N64, dt=.0025, T=2, spatial means. 801 nodes, 408 warning nodes; max tail .28268388898. Linear interpolation of stock crossings, trapezoid integration, independent postprocessing (not exact continuous crossings).
K=2: rho->1/4 at .41265494805->.84758496065, B 1.97285297402->1.92294743674, F .12330331088->.48073685918, physical E loss .04990553728, F signed input .37882677148, F loss .02139361248, B loss .04990563893, F residual 3.89315e-7, B residual 1.01652e-7, normalized window memory .18027632219, source integration defect 3.71945e-7, max tail .01846873826, no warning in 176 bracketing nodes.
K=4: rho->1/4 at .76148554735->1.31818949869, B .73413864942->1.17171355914, F .04588366559->.29292838978, E loss .15066517168, signed B input .57366448383, B loss .13608957958, F input .31909478342, F loss .07204979584, F residual -2.63380e-7, B residual 5.46324e-9, normalized window memory .18561756858, source defect -2.90280e-7; 136/225 warning nodes, max tail .14454217163. These two windows overlap: never add their physical losses.
Sampled positive-excursion grid pairs of length <=1/(nu K²), normalized by full-history sampled max B: K2 max .40230101061, clean-only .24316079417; K4 max .31536977875, clean-only .04141911418. Conditional threshold .11633302721567. K2 201295 pairs (25651 clean), 103864 above threshold (7374 clean); K4 122760 (3828 clean), 59785 above (0 clean). These heavily overlapping pairs are not independent events. Low K threshold exceedance is not a failure of the conditional high-K theorem; sampled max B is not certified continuous sup. No claim of absence of violations in continuous windows. Source-memory quadrature discrepancies max 1.826e-6 and 1.657e-6. K2 duration in viscous units .00869860025, K4 .04453631611. Only two actual interpolated threshold transitions, one warning-contaminated; neither has continuum error bounds. Actual vector Duhamel Q absent (archive stores moments, not full fields). If exact endpoints satisfy the premise, the known geometric bound gives ||Q||²>=2B(t)sin²(arcsin sqrt(r)-arcsin sqrt(rho)), via isometric lifting (sqrt W,sqrt(1-W)), heat-weight monotonicity and distance to a cone. Cauchy-Schwarz in Duhamel gives integral ||A||²>=2nu||Q||²; this is stress cost, not dissipated kinetic energy. Sampled Q² floors .27543771085/.16783303294, not measured Q.

## Global B_n and disjoint physical budget
Use NS MATEMATIKA §4/6 Z=enstrophy/2, d tau=Z dt, H=(P-D)/(2Z²), B_n=H_n+4 integral_0^tau_n H² d tau (different B from RAW08). For disjoint successive first doubling windows define L_n=B_n-B_(n-1)+H_(n-1)-H_n=4 integral H² d tau. Cauchy gives L_n d_n >= (log2)², hence Delta E_n=2nu d_n >=2nu(log2)²/L_n. Positive L_n for actual hits; not assuming monotone B_n. Thus sum 1/L_n <=E0/[2nu(log2)²] and a fixed-data O(n log(n+1)) upper bound on L_n would suffice, not established. This localized consequence of §4 avoids charging past action twice, not a new independent physical budget. Dimensions H,L time for T3 means (time/volume with R3 integrals).
Three sampled first records t=.67393151680,1.01785602708,1.40484937503; B_n=.18031050977,.23746832017,.24052470779; L_n=.10486841326,.08320016761,.04387470776; energy costs .05246305654,.05860161254,.14352044414; local price estimates .04581484539,.05774664014,.10950568982. Local identity defects max 4.56331e-7, whole path B identity max 6.50416e-7, max energy-clock quadrature defect 1.315e-7. Record 1 no sampled warning, record 2 16/140, record 3 156/156. Signed pressure dose per record +.06914050626,+.01845683302,-.10823068972; physical Pdot remainder -.00139823085,-.02162781126,-.10070912727. Keep remainder; third record not continuum-resolved.
Disjoint annuli from differences of archived tails: E_i'=Pi_i-D_i^loss; Pi_i is NET nonlinear transfer, not full pairwise T_ij matrix. For third record, [0,2) stock -.31640976724 / net input -.30827352886 / loss .00813598977; [2,4) -.09195639210 / -.06846979220 / .02348607725; [4,6) +.02926727648 / +.05511857895 / .02585137454; [6,8) +.11146121437 / +.13209503412 / .02063447661; [8,10) +.05777610260 / +.07259641964 / .01482043151; [10,12) +.02932933261 / +.04075905019 / .01142974139; [12,infty) +.03701178915 / +.07617423816 / .03916241034. Max absolute annular residual across all records 2.015e-6. All sums use disjoint bins, no doubling of nested tails or material energy. Source pressure Hessian is not boundary traction. These are replayed Galerkin diagnostics, not independent full-state DNS convergence.

## Minimal replay recipe
Python/Numpy with downloaded ZIP:
```python
import zipfile,json,numpy as np
from scipy.integrate import trapezoid
z=zipfile.ZipFile("bn-N64-steps800.zip")
r=[json.loads(s) for s in z.read("scale_stream.jsonl").splitlines()]
t=np.array([v["t"] for v in r]); E=np.array([v["E"] for v in r])
Z=np.array([v["Z"] for v in r]); nu=.005
get=lambda k,f:np.array([v["bands"][str(k)][f] for v in r])
for K in (2,4):
    def ramp(f,g):
        return get(2*K,f)+(get(K,g)-get(2*K,g)-K*K*(get(K,f)-get(2*K,f)))/(3*K*K)
    B=E if K==2 else get(2,"E")
    JB=np.array([v["transfer_total"] for v in r]) if K==2 else get(2,"Pi")
    DB=2*nu*Z if K==2 else get(2,"D")
    F,J,D=ramp("E","Z"),ramp("Pi","PiZ"),ramp("D","DZ")
    X=F-B/16; lam=31/32*nu*K*K
    P=J-JB/16-D+DB/16+lam*X
    # crossing of q=c: linearly interpolate zero of F-c*B
    # over eligible [s,b]: integrate P*exp(-lam*(b-t)),
    # compare with X(b)-exp(-lam*(b-s))*X(s).
```
## Checkpoint and next action
Main #442 merged; #444 REFINE registered; #445 BN active, N96 dt .0025 and .00125 not yet complete. Do not duplicate. NS1.0 run 50313963610 existing CI success; same results hash 98b82... as previous checkpoint REFINE-SIGNED73, not a new physical finding. ORCH25 run50309420659 38 iterations, 0 admissions, 3 residual improvements; lemma run50310525500 success, not general proof. Review main GLOBAL_SYNTHESIS.json, HARMONIC-COST07, RAW08-DISJOINT-RECORD-COST31, RAW08 and NS MATEMATIKA. Prior PDFs and plan located in library, title/opening snippets only, not full reread; EXIT63_PENDING still reports binary upload pending. Branch protection read 403; main not edited. No new native CORE/NEMESIS/NHC execution, no full independent NHC review; no new PDF version. Next: use same adapter on the two matched N96 artifacts when available, separate N and dt, check exact same record corridors and warning flags; try to bound local L_n or equivalent fixed-data cumulative B_n, not simply show finite costs on a finite sample. R3 and all-data regularity OPEN.

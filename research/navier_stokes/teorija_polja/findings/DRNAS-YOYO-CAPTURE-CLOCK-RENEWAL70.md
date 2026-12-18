# P0 CAPTURE-CLOCK-RENEWAL70 — 18 December 2026

Scope: exact smooth-prefix consequence, conditional continuation, and actual periodic archive replay. No global proof, no native solver dispatch or DNS. Main baseline 081949dd6be125285278a02eb17361e3816ca9c1. Prior CAPTURE08 code: [renewal.py](https://github.com/Frane12/DRNAS-GENESIS/blob/6353e67ee9dbefa4d28bc20f1ea4e26968b9a6c9/research/navier_stokes/teorija_polja/capture08/renewal.py). Ledger [#416](https://github.com/Frane12/DRNAS-GENESIS/issues/416#issuecomment-7837830330), CLOCK directive [#300](https://github.com/Frane12/DRNAS-GENESIS/issues/300#issuecomment-7791056260). This does not modify existing P0/RAW08/B_hi criteria.

## Exact tail renewal price

On a sufficiently smooth unforced incompressible NS prefix on R³, with finite energy and positive initial enstrophy, let E=||u||²/2, Z=||omega||²/2, P=int omega·S omega, D=nu||grad omega||². Integration by parts gives E'=-2nu Z, Z'=P-D. The same identities hold for consistent volume-averaged periodic quantities. Define tau=int Z dt=(E0-E)/(2nu) and J=P/(2Z²) at positive Z. Then d log Z/dtau=2J-D/Z². In particular tau<=E0/(2nu), with no assumption that Z is monotone.

Fix r>1 and let t_n be the successive first hitting times of Z_n=r^n Z0. On each completed record block let
    S_n=int_(t_(n-1))^(t_n) (P')_+ dt/(2 Z_n²),
    A_n=int_(t_(n-1))^(t_n) P' dt/(2 Z_n²).
Both have the dimensions of J; A_n is signed, S_n is the positive variation of production P, NOT positive work P itself. Exact recurrence:
    J_n=r^-2 J_(n-1)+A_n,
    (J_n)_+ <= r^-2(J_(n-1))_+ + S_n.
No independence of past records is assumed.

Use the last crossing s_n of the lower level Z_(n-1) before t_n. On [s_n,t_n], Z>=Z_(n-1), and P(t)<=P(t_(n-1))+2 Z_n² S_n. Therefore
    J(t)<=M_n:=(J_(n-1))_+ + r² S_n.
It follows by integration of d log Z/dtau that M_n>0 and
    tau(t_n)-tau(s_n)>=log(r)/(2 M_n).
Corridors are disjoint. In particular, if infinitely many records are completed, sum 1/M_n <=2 tau_budget/log r, where tau_budget=E0/(2nu).

For any completed record range k..N, let L=N-k+1 and delta_tau=tau(t_N)-tau(t_(k-1))>0. Cauchy and the corridor bound give
    sum_(n=k)^N M_n >= (log r)L²/(2 delta_tau).
Let q=r^-2. By summing the geometric recurrence,
    sum_(n=k)^N M_n <= (J_(k-1))_+/(1-q)+(r²+1/(1-q)) sum_(n=k)^N S_n.
This gives a finite-block necessary renewal price, including inherited memory, with no counting of overlapping corridors and no assumption on the sign of P'.

For an infinite sequence, choose k=floor(N/2)+1. The reciprocal tail tends to zero, hence sum_(n=1)^N M_n /N² -> infinity by Cauchy. Apply the geometric upper bound with k=1:
    (E0/(2nu)) * (sum_(n=1)^N S_n)/N² -> infinity.
Thus a trajectory-specific finite O(N²) positive-renewal upper envelope even along an unbounded subsequence of completed records excludes unbounded enstrophy and, by standard strong H¹ continuation, finite-time breakdown. This is a sufficient conditional criterion; the required upper envelope has NOT been derived from NS. In R³ integrals J,S have units time/volume, tau volume/time. For volume averages the corresponding units are time and inverse time. The product is dimensionless. No claim of literature novelty or independent pressure dissipation.

## Actual archive audit

Five priority runs (GEOMETRIC23 49648202110, IMPULSE24 49648784770, UNIFIED25 49649696068, EVENT26 49654108754, EPSILON27 49660793690) have 54 success jobs and 54 artifact IDs, unchanged from prior audit. No repeated old log replay. New CAPTURE06/07/08 run IDs: 50274641609, 50275594513, 50276328278, 50276134150. At initial scan 1 and 3 jobs remained running in 06/07, both 08 replays successful (2 and 6 jobs). Nine selected new logs read.

Ten original downloaded archives independently CRC/SHA256 verified against metadata. Artifact IDs: 17216867907, 17217285897, 17218001367, 17217074251, 17217140625, 17215019611, 17217325482, 17216563761, 17217586856, 17217103539. CAPTURE08 replay contains 16 case JSON files, including repeated/scaled inputs; not independent samples.

Matched TG pair N48: amplitude 1/2, nu .005/.01, dt .005/.0025, T 5/2.5. Fixed periodic geometry, Re=115.4700538379, initial ell²=E0/Z0=1/3 (using volume averages). Exact NS scaling u_a(t,x)=a u(at,x), nu_a=a nu, p_a=a²p, E and Z scale a², P and D a³, J scales a^-1, tau a. Both series have 1001 nodes. Max relative-to-peak discrepancy after correct scaling of t,E,Z,P,D,Pdot,J,tau,H,U,U_pressure,Q is 2.75e-15. This verifies discrete scaling covariance, not independent predictive accuracy.

Fixed initial clock theta0=nu t/ell0². E/E0 first downward crossing .90 at theta0=.03003127381; .50 at .06713457157, bracket [.067125,.0672]; .20 and .01 censored. Physical half-times 4.4756381 and 2.23781905. All four Z/Z0 downward thresholds censored. Final E/E0=.4164424745, Z/Z0=5.02407844; Z peak ratio 5.98499132. Integrated instantaneous energy-clock identity defect <=1.61e-7 (trapezoid, not independent prediction).

Grid-only comparison same dt N32/N48: E50 theta0=.0668823670/.0671345716 (relative difference -.376%); max differences normalized by N48 peak of Z,P,J,Q are 20.82%,52.51%,18.07%,36.41%. Thus energy normalization can look stable while critical diagnostic histories do not. Matched amplitude scaling is not an independent time-step convergence test.

CAPTURE08 quarter-octave TG48 adverse positive S_n rises twice among 10 records; TG32 stress once among 16; do not assume monotonically weaker renewal. Replay clock inequalities are sampled, not interval certificates. Random seeds23/137/211 E90 theta0=.03458645/.03259936/.03317919, Re108.78/113.08/112.79 (not exactly matched Re); E50 censored. Shear Z90 crossed while E90 censored; Beltrami short horizon all censored. No geometry-independent collapse asserted.

## Reproduction outline

For each original history.csv, compute ell0²=E[0]/Z[0], theta0=nu*t/ell0²; report first downward threshold with its bracket, or censor. For the energy identity independently trapezoid-integrate nu*Z/E and compare against -log(E/E0)/2. Match TG physical time via t_base=2*t_scaled and divide scaled columns by their expected powers of 2. For renewal read each renewal.json's series records, retain signed and positive contributions separately and never sum overlapping factors. Compare N32/N48 on shared time grid. These are stored histories and scalar diagnostics, not raw continuum velocity histories.

## Open obligations

No new DNS, no native CORE/NEMESIS/NHC, no full N256 velocity or material traction replay, no full historical CLOCK matrix. Existing CAPTURE07 refinements are active; no duplicate dispatch. Original K/epsilon signed pressure criterion remains distinct: see CORE-EVENT-EPSILON-RECORD28-AUDIT.md. B_hi cannot be reconstructed from CAPTURE scalar histories. Next: use completed refinements for independent N/dt checks and attempt a universal upper envelope for actual positive production renewal on a fixed trajectory. R³ regularity remains OPEN.

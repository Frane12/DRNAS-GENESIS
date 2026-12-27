# COUPLED PRODUCTION & QUADRATIC BRAKE: Q audit

Full unforced 3D periodic incompressible Navier–Stokes Fourier Galerkin evolution. Definitions E=||u||²/2, Z=||ω||², H=P-D=Z'/2 and J'=H_+²/Z³. Q=2EH/(νZ²), φ=H_+/(2Z²). On smooth flows E'=-νZ, Q'=2EH'/(νZ²)−(νZ/E)Q(2Q+1). Product-rule derivative: Q''=(2/ν)[(E''H+2E'H'+EH'')/Z²−4(E'H+EH')Z'/Z³−2EHZ''/Z³+6EH(Z')²/Z⁴]. φ'+2J'=1_{H>0}H'/(2Z²) a.e. No claim that Q', Q'', or the joint storage has fixed sign.

Previous trajectories from ns_sat_optimal_dynamics: no reruns. Numerical derivatives computed using five-point local polynomial interpolation on actual timestamps, including first/last stencils. For very small Q'' (16 witness short), finite differences differ across grids and **do not determine its sign**. All numerical jets are finite-resolution diagnostics, not exact continuum proof.
- ID14 N40: Q0=.3931698078, Q'0≈−20.61085,Q''0≈−242.73; Q(t=.06)=−.7097049, φ+2J from 2.62955e−5 to 4.7284e−7. One H sign crossing, no later positive sample.
- 16-positive-mode long witness: Q0=.0480859321, Q'0≈−.002021066, Q(t_s=13.8,N40)=.0202881. No positive Q' observed on guard-passing sample prefix. Time rescaled by u,ν scaling α=1e−4 (t_original=α t_s). δ convergence only through t_s=4.6 in prior audit. No H<0→H>0 reactivation.
- Prior 3-positive-mode triad N40: Q0=1.1311537653,Q'0≈52.55999,Q''0≈−2125.762; Q rises to 1.552905744 at t=.01; all sampled Q'>0 and Q''<0. φ+2J rises by 46.5%, demonstrating non-monotone storage across examples.

## New rational high-Q initially accelerating triad
Exact initial Fourier ks=[[1,1,0],[2,0,1],[3,1,1]], x=[-1000,-1000,-1000,-4000,-1000,0,-1000,-1000,-4000,-1000,2000,0], same transverse p=k×e1 (fallback e2), q=k×p basis as previous witness. ν=83/260700. Exact rational jet externally reproduced: H=24651/50; Q=9033255/69169; Q'=108908705217759932/32802362444225; Q''=159027686069607909132053578/11807588409025958443125, all strictly positive. This alone rules out general pointwise Q'≤0 or Q''<0 when Q'>0. 

DNS code uses all retained Fourier degrees, no constrained witness support; dealiased projected rotational RHS, full diagnostic quadratic output padded to include all interactions. RK4 with energy/J stage quadrature. Spatial cutoff floor((n−1)/3), D-tail on max |k_i|≥ceil(.8 cutoff). Prospective stop at first sampled D-tail>1e−4 OR B_out>1e−4, gate-failing sample marked in raw CSV and excluded in audited derivatives. N32/N32 dt/2/N40 to .01, extension to .02 with same initial field and respective dt. N32 guard stops at .02 (valid through .0198); N40 passes to .02. N40 t=.01: Q=164.30505984, Q'>0, Q''≈3439.56; every accepted .01 sample on all three resolutions shows H>0 and Q',Q''>0. N32 dt/2 initial numerical Q'=3320.1482180658,Q''=13468.2619763, matches exact values. 
- Q'' first negative sampled value at t=.0138 on all three extended controls, Q' peak near .0136. N40 t=.02 Q=198.37095588,H=773.076951, Q'≈3394.4034, Q''≈−4971.67, φ+2J=.00015439538, J=.00000200463448, E loss=.0101222079 of E0=105. D-tail 3.81e−7, B_out 1.39e−10. 
- New triad initially has H=493.02, Q=130.59687143, both grow through endpoint. Finite-time loss of acceleration (Q''<0) is NOT H quenching or refill: H and Q keep increasing, and no H-negative episode occurs during accepted intervals. No cumulative bound proven.
- N32 dt/2 at .0198 Q=197.69153932735 and Q''≈−4863.83984, agreement with same N32 dt=.0001 validates temporal control. N40 spatial comparison adequate for qualitative signs on common prefix. 
- Initial δ≈.9999733, so this is high-Q small-viscosity accelerating witness, **not** near-perfect optimal-recharge witness.

## Reproduce
```
python q_triad_dns.py 32 .0001 .01
python q_triad_dns.py 32 .00005 .01
python q_triad_dns.py 40 .0001 .01
python q_triad_dns.py 32 .0001 .02
python q_triad_dns.py 32 .00005 .02
python q_triad_dns.py 40 .0001 .02
python q_audit.py Qnew40long_raw.csv 83/260700 .02
```
Prior audit inputs reside in ../ns_sat_optimal_dynamics; use corresponding viscosity and accepted horizon in summary/previous README. Numerical results are not continuum certificates.

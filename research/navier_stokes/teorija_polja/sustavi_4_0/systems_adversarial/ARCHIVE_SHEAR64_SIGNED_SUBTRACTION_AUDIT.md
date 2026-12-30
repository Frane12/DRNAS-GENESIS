# DRNAS — shear 64³: signed subtraction and independent native field audit
30 December 2026. **Finite periodic MAC diagnostics only; GLOBAL REGULARITY OPEN.** No new reserve, no use of protected 3/4 D3.

Archive (public): https://github.com/Frane12/DRNAS-GENESIS/releases/download/zadotsona/DRNAS-1798571103928-64x3-1798571120199.zip
SHA256 ac2dc60510f8eca34eb1a2806e9d4040d508f79759e14af1354add263b28d273; downloaded bytes match GitHub's declared digest. 65 entries, 190 history rows, 189 steps, 3D shear scene 6, ν=.004, periodic [0,2π)³, positive MAC faces, FP32 Vulkan. history.csv and records.csv byte-identical (do not duplicate). All seven lab record-field SHA256 checks pass; additional terminal state makes eight full velocity fields, only six include saved pressure. This is not a dense full-field trajectory. Note convention: Z_history=½<|ω|²>; feedback/record_fields Z is twice that, using full norm. Native temporal derivative Y=Z_history', D=ν<|Lu|²>, H=Y/(2Z_history²).

## 1. Independent signed temporal ledger
Read all actual 190 rows and integrate each channel by trapezoid on its actual time grid, without duplicating any row or taking absolute values. At t=4:
| channel in H0 + ∫Y'/(2Z²) | independent value |
|---|---:|
| initial H | −0.007830853143914 |
| stretch | +0.770520096405219 |
| pressure isotropic | −0.070165567434374 |
| pressure anisotropic | +0.069631770782541 |
| viscous vorticity | −0.036913241140214 |
| viscous strain | −0.000139884857655 |
| minus D' | −0.063493340142921 |
| center discretization residual | −0.007010912352040 |
| MAC reconstruction residual | +0.004744458037171 |
| TOTAL | +0.659342526153812 |

Total agrees with archive B_G within 2e−15; B_via_H=0.659340972987409, difference 1.55317e−6. Independent J=∫Y²/Z³=0.588242417355739; E balance defect −1.10878e−7, Z balance defect 7.13233e−6. Pressure subtotal −0.000533796651833; 99.61816% cancellation of the two absolute signed integrals. Net negative integrated pressure is not the main negative curvature contribution. Viscous channels plus −D' sum to −0.100546466141; retained numerical residual sum −0.002266454315. These are signed contributions to this functional, not a second kinetic budget.

E declines .5108→.4752177936 (6.966%); Z increases .510389824→2.203325152 (4.316946×). Two completed crossings t≈2.078032 and 3.765479. H peaks .30781203047 at t=1.15126825569 and declines 76.90% to .07109855563; yet Y remains positive through t=4. The pressure sum changes from negative to positive at interpolated t=1.2818472; Y' changes from positive to negative at t≈3.9506738, while Y stays +0.690316 at end. No demonstrated Z maximum/reversal or later recovery: endpoint is still a new record. At t=4 the instantaneous Y' ledger is
+0.365681 stretch +0.00968912267 summed pressure −0.141757 viscω −0.00153906 viscS −0.2393709456 D' plus (−0.00079837) combined spatial residual ≈−0.00809573732.
The actual first loss of acceleration comes with increasing viscous and D' terms, not with pressure necessarily switching negative. The maximum H precedes the Y' zero by ~2.80 time units. No universal peak order inferred.

## 2. Independent full native fields
Use pinned existing independent MAC implementation at main 8f1ca5414fe23b164070ddeb56ebd64c9530e06c / research/navier_stokes/ns_sat_optimal_recharge/dynamic_reciprocal/tg_causal_verification/tg_mac.py (file SHA256 3ea1893ae2d4118de8aa81550b0db276b40903dec33841e447b926a3f9d05c69). Convert [component,z,y,x] to [component,x,y,z], then roll each positive-face velocity one index forward on its own axis to the negative-face convention of the code. No re-integration, no input smoothing or projection. In FP64 recompute conservative native transport, full discrete pressure Poisson solve, viscosity and v=F(u). Differentiate the projected quadratic transport by exact polarization DN(u)[v]=(N(u+v)−N(u−v))/2, j=DN(u)[v]−νLv. Compute Y'=<Lv,v>+<Lu,j> where L is negative Laplacian. This directly audits the full signed curvature, not only a saved scalar.

Maximum absolute discrepancy over 8 fields: E 7.85e−9; Z (half native norm) 1.953e−7; P 1.112e−7; D 2.846e−8; Y' 4.237e−8. Max discrete divergence 3.34e−6; max nonlinear energy work absolute 1.06e−10. For six saved pressures the maximum relative L² discrepancy is 2.94e−7. These are raw field re-evaluation checks, not spatial/time convergence. At t=4 reconstructed P=.944075509155652, D=.253759397718111, Y=.690316111437541, Y'=−.008095719185061. Archive Y' agrees to 1.82e−8 in absolute value.

## 3. Full high recipient vs its own self-action
Same raw velocity, fixed receiver |k|≥16, using native MAC projected nonlinearities of low/low, mixed, and high/high velocity fields with the same discrete L. Compute P_self=<L u_H,N(u_H)>, D_H=ν||L u_H||², P_all=<L u_H,N(u)>; mixed is their exact difference after subtracting LL and HH. All signs retained.
| step | t | P_self−D_H | P_all−D_H |
|---:|---:|---:|---:|
| 0 | 0 | −5.7722e−13 | −5.7722e−13 |
| 96 | 2.06908 | −6.60706e−8 | +4.07502e−7 |
| 97 | 2.09110 | −8.67980e−8 | +5.23251e−7 |
| 98 | 2.11310 | −1.13344e−7 | +6.67888e−7 |
| 176 | 3.75302 | −.00303136908 | +.00389317167 |
| 177 | 3.77309 | −.00322266566 | +.00409222131 |
| 178 | 3.79315 | −.00342392563 | +.00429973580 |
| 189 | 4 | −.00620220391 | +.00697503399 |

Terminal low-low into high +.0114318620969, mixed +.00174537580057, self +.00000613048772, D_H=.00620833439672. Low/mixed transfer supplies over 99.95% of positive aggregate high production; high self remains negligible, and self minus viscosity is negative across both record endpoint triplets. The whole high receiver nevertheless grows in all six sampled record-neighbor states. Same mechanism survives the direct audit at terminal. Independent exact MAC split agrees with archive native transfer (terminal each channel difference <4e−10). This is concrete evidence why self-coercivity alone does not close regeneration. The first tiny record high signals should not be given continuum significance before convergence; the second triplet has much larger signals but quality flags.

## 4. Audit gates
119/190 quality masks zero, 9 early bit32, 62 late bit2 (from k=128, t=2.761989 onward); terminal h/η=2.249039, Z largest at endpoint, spatial residual P_mac−P_geom=.0108056. Second doubling is not resolution-certified. Both record-cost ratios 1.08527 and 1.08897 vs their scalar minima are finite observations, not a uniform gap. No dt/2 or independent higher resolution supplied, no rigorous continuous trajectory. The new fixed annular material-pressure remainder on main 8f1ca541 is a distinct observable requiring the true backward material adjoint on a dense same-history trajectory. Seven record fields plus terminal do not supply that information, and an instantaneous arbitrary detector is not a substitute. Next obtain matched N96/N128 and dt/2, from the same analytic t=0 profile; test normalized H, derivatives, transfer, and signed pressure at the same actual times before any continuation or singularity inference.

## 5. Reproduction pseudocode
Use the named independent MAC module with NU=.004. For each file verify hash, unpack FP32 little endian, transpose(0,3,2,1), and set u[j]=roll(a[j],1,axis=j). Let v,p,N,l,c=g.tangent(u), where l=Δ_h u. j=g.project(−(g.convection(u+v)−g.convection(u−v))/2)[0]+NU*g.lap(v); Ydot=−ip(g.lap(v),v)−ip(l,j). For the high split hi=ifftn(fftn(u)*mask), lo=u−hi, Lh=−g.lap(hi); Pself=ip(Lh,g.project(−g.convection(hi))[0]), Pll similarly lo, Pall=ip(Lh,N), D_H=NU*ip(Lh,Lh). Mixed=Pall−Pself−Pll. For the normalized integrals use np.trapezoid(history[channel]/(2*history.enstrophy_mean**2),history.t), reversing sign for Ddot. All inner products domain-average, no additional sample weighting.

# Joint axial anisotropic pressure and negative deformation square (actual full periodic NS)

Same 40 prior strict actual selected fields and same 19 additional actual broader eligible rows, ν=.001. Full Fourier projection and pressure tangent retained. True material axial chord, G diagonal along axis by reflection, s=∂₁u₁,t=∂₂u₂,w=∂₃u₃, d=t−w, b=−〈s〉, a=〈K⁰₁₁〉. 
Qneg=(1/2)Var(s)+(1/6)〈d²〉≥0. Exact local material:
 Ds=−s²−K₁₁+ν∆s,
 Dd=s d−(K₂₂−K₃₃)+ν∆d.
Both identities checked against full exact Eulerian u_t plus transport at every initial selected axial field. Moving chord derivative of average 〈F〉 is 〈D F〉+Cov(s,F). Thus:
 Qneg′=〈(s−〈s〉)Ds〉+(1/3)〈d Dd〉
       +(1/2)Cov(s,s²)−〈s〉Var(s)+(1/6)Cov(s,d²).
First two terms split exact self-deformation, pressure and viscosity. Last terms moving chord geometry, not dissipation. Direct independent differentiation of squares and mean checked. Exact intrinsic b′=.5b²+a−Qneg−ν〈∆s〉 checked every row. All signs via rational Fourier integrals polynomial in 1/π, Machin bounds. No independent forced sign.

Counts:
- Prior40: a′>0 only2, negative38; Qneg′ positive6, negative34; net a−Qneg positive40, net′ positive2, negative38; b′ positive40. Both prior positive a′ have decreasing Qneg and increasing net.
- All59: a′ positive8 (one a≤0), Qneg′ positive9, negative50, Qneg′ visc term negative59, pressure term negative49 positive10. Net positive53, net′ positive9, b′ positive55.
- Seven a>0,a′>0: Qneg>0 all7; Qneg′ positive1, negative6; Qneg′ pressure negative7, visc negative7, self positive6 negative1, geometry positive7. Net′ positive ALL7, net positive5, b′ positive6.
Native CORE 8/8 (6 SAT model verified original clauses and exact witness recomputation, 2 DRUP checked finite UNSAT), no CDCL fallback. Finite panel only.

Exact causal counterexample of simultaneous increasing negative square *and* increasing net growth: abc=(-3,0,1,0),h=-3,ν=.001,H=23373/16000>0, a≈3.94671356,a′≈7.72282053,Qneg≈2.47083165,Qneg′≈1.23336801, net≈1.47588191,net′≈6.48945252,b′≈1.67534118; axial visc−.00318310, Qneg′ parts self+3.66958019, pressure−4.01906716, visc−.01125761, moving chord geometry+1.59411259. Thus actual negative-square growth is compatible with stronger net pressure feedback; no mandatory domination.

Strongest simultaneous growth prior abc=(2,−2,2,2),h3,ν=.001, H=47181/16000. a′13.79071017,Qneg′−3.37272078,net′17.16343095,b′14.92085216; Qneg′ self+7.23305708, pressure−12.92179069, viscosity−.01614002, geometry+2.33215286. Positive pressure mean derivative and negative Qneg′ pressure term coexist. Axial ν contribution to b′ positive+.00063662 (not negative-square gradient dissipation); this is a signed viscous redistribution. Fixed viscosity interval a′>9 proved previously, ν→0 makes this ratio arbitrarily small across different ν, not a trajectory.

## Exact adversarial Pareto ranking
Of 7 positive-a and positive-a′ rows, require actual b′>0 (6 rows, two reflected duplicates). Objectives maximize a′/b³, b′/b², minimize Qneg/b² and |actual axial viscous contribution|/b². Separately report signed ν term, a/Qneg, net/b² and net′/b³. Positive normalizing b exact, ratios rational interval division. All six nondominated within this finite eligible set (tradeoffs, not universal optimum). 77 independent exact polynomial sum/derivative checks. Representative values (previews):
| configuration (abc;h) | a′/b³ | b′/b² | Qneg/b² | |visc|/b² | net/b² |
|---|---:|---:|---:|---:|---:|
| (2,-2,2,2);3 |53.44982|36.81573|8.78635|.00157080|36.31416|
| (2,1,1,-3);2 |.54933|1.83706|.388882|.000698132|1.33776|
| (1,2,-3,-1);-4 |29.63926|17.74574|4.80549|.00942478|17.25516|
| (-3,0,1,0);-3 |29.93199|4.13374|6.09653|.00785398|3.64159|
| (0,0,-1,1);-3 |21.70343|.363827|1.68649|.00785398|−.128319|
The strongest a′/b³ alone (2,-3,0,3);1 has 205.257 but b′<0, EXCLUDED from simultaneous growth. Minimum negative-square and viscosity-magnitude candidate (2,1,1,-3);2 has a=6.2980,Qneg=1.41847,Qneg′=−3.66558,a′=3.82682,net′=7.49240,b′=6.70079; true axial visc contribution −.00254648. NEMESIS notified of actual configurations; no forced continuation claimed here.

All strict initial signs persist on some actual local smooth time interval for each fixed periodic datum by smooth local NS uniqueness and continuity, exact axial reflection preserved. No quantitative interval, cumulative universal bound, or R³ conclusion. Distinct initial configurations not episodes of one history, ¾D3 undisturbed.
Native artifact all 59 exact rows, CNFs and certs https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51831481259/artifacts/17865958452 SHA256 85352dbc487e3d4ee7bac6d1929cc6e892dc291a14fb5790f6fb3ee33d20d1a8.

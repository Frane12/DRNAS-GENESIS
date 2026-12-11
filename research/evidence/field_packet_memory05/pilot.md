# FIELD-PACKET-MEMORY05 — actual pilot, 11 December 2026

Native campaign head aadd435701725dba26347a2af3ab9638268ebc39, run https://github.com/Frane12/DRNAS-GENESIS/actions/runs/48687093724. At pilot write both native jobs are in progress. Native proof/countermodel results not yet verified.

Numerical pilot: saved periodic 64^3 reference checkpoint from t=.60, file checkpoint_reference_64_0.04_0.01_0060.npy, SHA256 8474568d5655799803cc97a96a4a935217a561d4b7bf0cfb6b928ad1df869337. Real full NS Galerkin base plus linearized tangent response. Fixed rank-one orthogonal localized solenoidal probe, centered (2.2,2.2,3.0), curl of exp(8 sum(cos(x-c)-1)) times selected axis, normalized L2 volume mean. This is not a material package. FFT 2/3 cut, RK4, t=0 relative to saved restart, no forcing.

PM05-03 instantaneous evaluations (not integrations): 12 combinations N=32,48,64, nu=.04,.005, axes 0,2. At N64:
nu,axis,symmetric norm squared,skew norm squared,hprime
.04,0,1.7633921732921791,87.34426601730662,-85.58087384401445
.04,2,2.2063787548595823,59.82170411951121,-57.61532536465163
.005,0,1.5071362986374974,87.34426601730662,-85.83712971866913
.005,2,1.9410002425854087,59.82170411951121,-57.88070387692581
Independent adjoint-form versus direct product numerical residual <=1.43e-14. N48->64 change of hprime for nu=.04 axis2 ~5.3e-5. Base enstrophy tail diagnostic at N64 t0 .000190729. The dominant skew term is NOT necessarily material braking; translation through the fixed probe may dominate.

Short actual time replay nu=.04, axis2, T=.12:
N,dt,alpha,beta,delta
24,.01,.6712396253919721,.9352428038489778,-.2640031784570059
32,.005,.6688938102279649,.9340259956807898,-.26513218545282474
32,.0025,.668893763859327,.9340259960395179,-.2651322321801911
At N32 fine timestep full perturbation kinetic energy .4666229523 (initial .5); complement energy .2429135186. Thus reduced projected amplitude must not be interpreted as physical dissipation. Return components at T: advection -3.3263073341, linearized deformation -0.0170618322, diffusion +0.0745393677. Time closure error <=2.23e-16, tangent energy identity residual <=1.0e-15, base energy identity residual <=5.8e-15, divergence <=8.4e-17 in stated normalization. Time-step change in delta 4.68e-8; N24->32 change .001129. End-time N32 base/tangent enstrophy tails .02029/.01080, so spatially incomplete. No explicit full two-time kernel reconstruction or independent material projection test yet.

Negative controls, N24 nu=.04 dt=.005 T=.12:
- U=0, multimode probe: hprime=.24035270853532836, delta=.0015426889739107686, perturbation kinetic energy .5 -> .4176473554867976. Exact heat solution comparison error 1.64e-12 in delta.
- U=0, single eigenmode: hprime ~2.33e-19 (numerical zero), delta ~-1.07e-18; exact comparison ~1.1e-16.
Thus positive memory relative to the scalar direct-only comparator can result solely from diffusion, even as energy decreases. This refutes interpreting its sign alone as nonlinear energy refeeding.

Analytic PM05-01/03/04: derived for fixed regular finite-dimensional dynamics; PM05-03/04 numerical pilot passed algebra/closure checks, convergence incomplete. PM05-02 two-time kernel, PM05-05 signed-work numeric test and PM05-06/07 moving-material validation remain open. No universal effective elasticity, rate law, physical feedback or R3 conclusion. NHC independent external audit pending.
Next: translating heat control, co-moving solenoidal probes with exact moving-projection connection, actual material delta G, independent held-out DNS and matched +/- perturbations. Separate signed transfer work from projected amplitude. Continue autonomously under existing hourly protocol and preserve negative controls.

Reproducible user-chat archive DRNAS_PACKET_MEMORY05.zip (file_id file_000000006c4481f48041a19e785c4e9f), SHA256 1661867a2da7c054db3b1aa28b047fa34f817cd27d97755182c41f6a81529b57; contains original checkpoint, replay.py, initial.json, short.json, controls.json, README. The binary archive is in the conversation, not asserted uploaded to this repository. SHA256 replay.py 3d3f520d07e5b04cceb7341a8612f9b3f2426270950eefffa4ebfd06122c763a; initial.json 31717708bbbb68b39340c70b66178a0171a99ac51f250d09096623b725a7d79c; short.json 6ba0d6aaeca4e71b0b822618053088d99e2e462ecbeaa8db1af5537e79179ea7; controls.json 854f1f4edf4905eec23953b142867e71f7d59523af931573d130e6f5decc540e.

# CORE-COMPOSITE-REFINE20 — matched 96/128 refinement, thermal ledger and path residual

14.12.2026. Targeted continuation of CORE-COMPOSITE-STRESS19, RAW-COMPOSITE-PROJECTION19 and RAW-HEAT-TAIL20. Full unforced incompressible periodic Fourier–Galerkin RK4, normalized spatial mean on T³; separate exact full-output polynomial tangent checks. General R³ regularity OPEN.

## 1. Executed method and matched controls
Verified the immutable original COMPOSITE-STRESS19 ZIP SHA256 dff9c5e7fb065bb78fa711530502b043f683e0fe10d3c5c57b0cb015d095a685 and internal SHA256SUMS. Original composite.py plus two cases and terminal heat-compensated ledger, integrated with the same four RK4 stages (split at T/2). Initial seed191903, same three band energies .7,.7,.6, same original normalized initial Fourier polynomial, ν=.002, dt=.0025, T=.12, strict component 3|mode_i|<n retention. Two new integrations, 96 RK4 steps, 14 samples, 42 cut-time ledgers, 56 triad tangent checks, six heat-compensated ledgers. Initial common-mode relative L² differences 80/96 and 96/128 equal zero as computed. No new closure, no native CORE dispatch; initial attempt to start a streaming terminal session was unavailable, normal local execution completed. The old 80 case is not a new integration.

|n|E(T)|Z(T)|P(T)|max Q4 edge|k(T)|net middle K24|
|---:|---:|---:|---:|---:|---:|---:|
|80|1.9692284779369633|79.90105497792814|428.72361164142774|.3933531995507697|14.590179622557912|.04888649539699323|
|96|1.9691666842540037|80.66717208348928|462.9614573656378|.3810639010024571|14.645432310587099|.04738959507313729|
|128|1.9691007784279573|81.55317341844207|512.4599444042591|.3754809699961418|14.689953134459632|.045111670783472106|

All three FAIL sampled .001 Q4 edge criterion. Relative endpoint differences 96→128 (finer denominator): E .0033470%, Z 1.0864094%, P 9.6589963%, moving k .3030699%, net middle K24 5.0495232%. Difference in P not monotonically smaller across these unequal refinement ratios. At 128 top1% sampled grid enstrophy share reaches .2791381190; at 96 .2670542316. Common Fourier cube 96→128 final relative L² velocity .0296245061, gradient .1639553388, Laplacian .4992371081; r≤9 corresponding .0007516260,.0010925239,.0012038571. 80→96 common cube .0404850897,.1915945678,.5173730676. Low-band agreement does not imply high derivative convergence. No matched dt-halving at 96/128; prior 64 time refinement cannot be transferred.

## 2. Thermal ledger on the same difficult trajectory
Fixed K, W=m_K(sqrt A) exp[-2ν(T−t)A], A=−Δ. Exact on smooth retained v because W commutes with G and <Wv,(I−G)N(v)>=0:
H_K(T)=H_K^heat(T;0)+∫_0^T <Wv,N(v)>dt.
The integral is a signed heat-compensated nonlinear work, not the net middle impulse above, and not a second dissipation channel. At K24:
|n|Hheat0|old half|recent half|signed sum|absolute ledger defect|
|---:|---:|---:|---:|---:|---:|
|96|.6048394970783457|.11018559262666289|.3941772008443599|.5043627934710229|.000020146463980852403|
|128|.6048394970783456|.11018054226356858|.4047747234053693|.5149552656689379|.00004884962349316346|
128 recent fraction .7860386142; matched relative signed integral difference .0205696939. The 96 K8/16/24 heat defects ≤2.63815e−5; 128 ≤5.77672e−5. Stage raw E/Z ledger defects on 128 1.42248e−6/.00403752; these are numerical quadrature/state consistency, not machine-precision interval certificates. Late contribution dominates these observed positive total integrals; no general terminal bound or time occupation theorem inferred.

## 3. Full-output and adjoint projection audits
For finite retained polynomial v with component bandlimit m=floor((n−1)/3), choose even padded FFT size p>4m. This retains all quadratic outputs and suffices for exact-in-arithmetic quartic scalar inner products, including cubic terms paired with v. Not all cubic outputs are claimed retained. New 96/128 final padded replays p=128/180 and old 80 p=108 padding control against original 160: |Jfull difference|2.91038305e−11, omitted norm relative difference 5.55111512e−17. 18 new field-weight corrections plus nine old field padding controls, no duplicate integrations.

|n|relative omitted L2|R L2|R H^-1|J_G|J_full|
|---:|---:|---:|---:|---:|---:|
|80|.3260477477682124|5.915654369309299|.1749555793706712|3393.5323069850856|10382.833739215363|
|96|.29152098508372926|5.256938351966351|.13249315956551416|4257.05813095365|10744.54817906185|
|128|.2280850900827602|4.049732316794383|.0771551072843955|5814.156202761893|10950.980190683651|

Full projected advection/rotation max difference 1.50891191e−14; independently evaluated pressure-Hessian and full operator J at 128 agree to 3.63797881e−11. All nine multipliers I,−Δ,Λ,m8/16/24, smooth RAW V8/16/24 satisfy Jfull−JG=<WR,R>+<Wu,DN[R]>=<R,M_W> at declared relative tolerance; max absolute combined defect across all 27 checks 2.72848411e−11. At 128 enstrophy combined bound 9624.119356 versus separate bound 93016.327798. Full J changes 1.8850551% 96→128, retained P still changes 9.659%. H^-1 residual decreases 55.90017% from 80 to128. The same-field corrections are not an error enclosure between exact and numerical paths.

## 4. Conditional path-error bridge
For exact smooth u and differentiable solenoidal comparison v, e=u−v, Y=||e||², r_v=v_t−νΔv−N(v), σ=||[−lambda_min(sym grad v)]_+||∞, zero-mean periodic fields (or sufficient decay/integrability in R³). Integration by parts cancels transport by v and e:
Y'/2+ν||grad e||²=−∫e^T sym(grad v)e−<e,r_v>.
Homogeneous H^-1/H^1 duality and Young give Y'+ν||grad e||²≤2σY+ν^-1||Λ^-1 r_v||². Integrating factor gives the corresponding conditional Gronwall estimate on a smooth comparison interval. Exact Galerkin r_v=−R, R=(I−G)N(v), with ||Λ^-1 R||≤||R||/ceil(n/3) for the strict periodic component mask. Verified that bound on all three final fields. For actual RK4, a differentiable time reconstruction and its temporal residual are needed. Neither endpoint residuals nor a heat ledger alone establish a path certificate or existence of the exact smooth comparison. This uses the original viscosity only. No global proof.

## 5. Reproduction and limits
New retained operator/geometric/RAW/mobility/occupation/triad algebra assertions passed declared floating tolerances: max new retained advection/rotation defect 9.50116433e−15; max weighted curvature tangent defect 1.07647224e−12; max RAW balance defect 2.37657116e−16; max triad tangent defect 2.77064477e−18. Trapezoidal signed memory and moving-log integration errors retained, not interval-certified. Local ZIP DRNAS_COMPOSITE_REFINE20_reprodukcija.zip 33,664,286 bytes SHA256 aaf5f54e7609502475a91f133d4a7bdde3d306dea8df4a5b6b69f354a9f2a2fe, CRC and 22 manifest entries verified; includes original immutable ZIP, both new initial/final Fourier fields, histories, code, logs, full selected results and path-bound note. Full summary SHA256 c35c4fd747af913c1d58b5d039a35c7af58f919857130b74b98f73be53e802cc. Source hashes composite.py 72a950bee07641f334db4bd6fb8145b0f2d942745d70facd6fe6c939986b62df, padded_audit.py 73ea11146bf1615529b9549ef04388858714fe714d7b8142fe1564eeb2f68282, compare.py c2a2ec98a5ed074e59ca303c6b97037acf512a700344970700519578e0d65906, summarize_refine.py e82ad4ae956f3f08f729703be15233e1f0369c244066637657345020daa51566. Extract original ZIP to source/ and verify original SHA256SUMS; OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python composite.py 10 11; python padded_audit.py mixed80 mixed96 mixed128; python compare.py; python summarize_refine.py. [Compact results](../evidence/CORE-COMPOSITE-REFINE20/summary.json). Local full ZIP/code not uploaded. Initial reviewed main f232021e1a45c8ea973f50912f08f06433c9f7c4, prewrite 2c6b294ddd34ce06c64a5b048efc6d409c1bfbc0. Concurrent RAW-ACTION-TUBE21 preserved, not re-executed or independently validated in this cycle. No new remote workflow, schedule or proof-ledger changes. Grid/padding and half-window choices autonomous. Next: matched high-resolution spatial/time refinement with time-resolved untruncated residual, validated reconstruction and error propagation; avoid energy-only acceptance. General R³ OPEN.

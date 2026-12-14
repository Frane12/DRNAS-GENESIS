# SHELL-CONSERVATION01 — conservation projection and exact radial countercontrol

14.12.2026. Main 83f18251238894ed690401c92abf55d4a80cea98. NS07–10, DOUBLE-LEDGER01. EGZAKTNO projection, OD-BAČENO universal positive pointwise radial defect on T³. R³ and interval control OPEN. No bibliographic priority claim.

## 1. Energy conservation only controls one projection

Use NS10 notation on the finite periodic Fourier shells: D_x=ν m(x) U_x/M, J_x=G(x)T_x/M, α_x=J_x/(2D_x) when D_x>0, 0 otherwise. D=ΣD_x>0, J=ΣJ_x, μ=J/(2D), V_rad=ΣD_x(α_x−μ)². For any real bounded shell function ψ, let ψbar=ΣD_x ψ_x/D. Exact weighted projection with Qψ=ΣD_x(ψ_x−ψbar)² and bψ=ΣD_x(α_x−μ)(ψ_x−ψbar) gives
V_rad = bψ²/Qψ + ΣD_x[(α_x−μ)−(bψ/Qψ)(ψ_x−ψbar)]²
when Qψ>0; when Qψ=0, bψ=0 and the lower bound is zero. Choose H={D_x>0, |G_x|≥ε max|G|}, ψ=1_H/G, zero elsewhere. Then bψ=Σ_H T_x/(2M)−μΣ_H D_x/G_x. Conservation ΣT_x=0 makes the first term −Σ_{x outside H}T_x/(2M). This latter term cannot be discarded: modes hidden by G=0 may transfer energy, and near-root factors require care. Bounds from different ψ are not additive unless orthogonalized. This is a lower bound for radial dispersion, not an upper bound for the actual source or signed work. The analogous weighted L² projection on R³ requires integrability and radial disintegration; no claim of a universal positive constant.

## 2. Exact smooth 3D periodic counterexample at a critical value

On the side-2π torus, use volume means, K=8, ν=1/100, c=ν²/(16K). Let a=c/ζ. Set the smooth divergence-free initial velocity
u=(0.1 cos(3z), −sin(3x), 2√a cos(15x+5y)+6√a cos(18x+5y)).
All occupied modes have radius ≥3, above the NS04 cutoff Q=(64/8)^(1/5); b=u at this instant. Their squared radii are 9,250,349. The two higher modes carry energies a and 9a, while the low modes have G=0. Thus B=10a, A=(319/32)a, C=(279/256)a. Write A0=319/32,C0=279/256; r=A0/(10+ζ), w=A0/(A0+ζ/2), s=C0/(A0+ζ/2), d=s(1−w), P=rs.
Set q*=3391/640 (q*K²=339.1). Choose ζ as the unique root of
A0/(10+ζ)+A0/(A0+ζ/2)−1 = (q*−4)A0/(12C0)=88363/89280.
Strictly decreasing function and exact rational endpoint tests at ζ=1/25,1/20 give existence, uniqueness, P in (.1,.2), P>d. Therefore q=4+12(P−d)/w=q*. No approximate tuning is needed for the proof.
For N(b)=−Π[(b·∇)b], the two vertical modes exchange via the horizontal shear: T_250=−15a, T_349=+15a. The z-dependent low mode generates only cross outputs with nonzero z-frequency and nonzero horizontal frequency, so cannot change the transfers of the occupied vertical waves or either occupied low mode. The purely horizontal low shear has zero self-work. T_9=0. The mode outputs of the vertical advection are solenoidal; projection preserves their work. This gives conservation exactly. The other nonlinear outputs have no occupied state at this instant. On the two active shells U_250=2a, U_349=18a and
2(339.1−250)=18(349−339.1).
Hence α_250=α_349=25/(594ν)>4. All other D_x=0. Consequently V_rad=0 exactly. The sign of growth is rigorous: G_349−G_250=w(31/256)+d/32; D=ν(349−339.1)18a(G_349−G_250)/M. Using ζ∈(1/25,1/20) gives D>1/50, D0<6/1000 by rational arithmetic. Since e=0 and J=2αD, P'=(2α−1)D−D0>0. S≥J²/(4D)>0. Local smooth NS existence from a trigonometric polynomial applies; no proof of persistence of zero variance or of passage across .2.
Thus any universal instantaneous V_rad≥κ S with fixed κ>0, even restricted to positive growth in .1<P<.2 at K8 on the torus, is false. Not a counterexample to R³ global regularity, or to an integrated/large-scale asymptotic condition along a fixed trajectory. S includes other (including unoccupied output mode) components; cannot conclude all nonlinear projection losses vanish. True z-dependence included; not an assumption of 2D evolution. 

## 3. Executed tests

Local Python check01.py (same-code replay only, not formal expert review): 3000 exact Fraction comparisons for weighted projection; exact rational endpoint and strict growth checks; full sparse complex Fourier convolution including all output modes for the counterexample. ζ≈.04788008716, a≈.00001631680405, P=.10820518769, P'=.15367304903, D=.02142607529, J=.18035416913, D0=.00525504480, S=.90499373472, numerical V_rad=2.40327e−31. Original NS10 ZIP independently rehashed and CRC verified. 9 fields × 3 predeclared diagnostic cutoffs ε=.01,.05,.2: lower bound explains .68326–5.42557% of observed radial variance. No cutoff chosen to optimize fit; the small bound does not establish that no stronger energy-based estimate exists. These are stored shell scalars, no new DNS. Local code SHA256 7c1389ccfc19605f36e4499f30b0317c7cafda19b475e6bd22bfbcd3eec22876; local result SHA256 b543e99c5b90ba19c7a36813b41f90d48008208af98af84c0979729f68620766. 
CI registered to replay the same proof checks and original NS10 archive (no additional evolution). Actual outcome to be read. Next focus on controlling coherent signed source and the actual joint physical/spectral dynamics, not a universal pointwise lower bound on radial incoherence. No duplicate simulation; concurrent VORTEX-DECAY05 preserved. H12, FT31-I, EXIT and global R³ OPEN.


## Završni CI audit
Run [49391068411](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49391068411), job 152015120497, SUCCESS. Reproduced 3000 exact checks, 27 archive projections; range 0.006832588201428107–0.054255741608186185. Exact radial-zero countercontrol retained. Output artifact 16809526162, digest from Actions metadata; not independently rehashed here. No new DNS in this campaign. See SHELL-BIRTH01 for the non-continuity of the radial diagnostic at empty-shell activation; it does not restore a universal pointwise fraction. R³ OPEN.

Independent archive follow-up: output ZIP 16809526162 SHA256 and CRC PASS; contained JSON SHA256 b543e99c5b90ba19c7a36813b41f90d48008208af98af84c0979729f68620766 matches the prior local JSON exactly.

# DRNAS — informacijska rekonstrukcija singularnosti (IRS-01)

Radni matematički formalizam / hipoteza, 29. studenoga 2026. Nije tvrdnja o novosti u literaturi niti dokaz da su sve singularnosti uklonjive.

## 1. Informacijski zapis

Za izvorni prostor stanja X, reprezentaciju Y i promatranu veličinu Q definiramo zapis (X,Y,P,L,F,G,Q,D). P:X→Y je projekcija ili promjena koordinata; L:Y→X je kandidat rekonstrukcije, F i G su izvorna i rekonstruirana dinamika, D je domena. Zabilježiti odvojeno:

- **Deficit jednoznačnosti:** postoje li x1 != x2 u D za koje P(x1)=P(x2)? Ako ne postoji globalni inverz, tražiti dopunske koordinate h i proširenu reprezentaciju (P,h). Lokalni rang Jacobiana ne dokazuje globalnu injektivnost.
- **Deficit stabilnosti rekonstrukcije:** je li rekonstrukcija ograničena u normi potrebnoj za fizikalni opis? Tražiti kvantitativnu ogradu ||L(y)||_X <= C(1+||y||_Y^p) s jasno označenom domenom i parametrima. Ograda mora biti jednolika pri uklanjanju regularizacije.
- **Dinamički deficit:** na glatkoj domeni provjeriti R(y)=D L(y) G(y)-F(L(y)). R=0 uz odgovarajući inverz, domenom i originalnim vremenom daje ekvivalenciju, a R!=0 zahtijeva kontrolu pogreške. Samo promjena vremena može pomaknuti konačno pucanje u beskonačno rekonstruirano vrijeme, pa je obvezna rekonstrukcija izvornog vremena.
- **Deficit opažljive veličine:** može li se Q rekonstruirati iz Y (Q=q∘P na D)? Ako ne, pronaći dvije slike jednake pod P s različitim Q. Ako može, odvojeno provjeriti ograničenost Q. Ograničen novi opis nije isto što i ograničen Q.

Dopustiti nove operatore, koordinate i funkcionalne prostore. Svaki kandidat mora imati navedeni tip, domenu, jedinice gdje su potrebne, dokaznu vezu s izvornom dinamikom i kontrolu protuprimjera. Dokazna memorija samo nakon registriranog NHC certifikata. Nije dopušteno redefinirati cilj tako da se divergencija samo sakrije.

## 2. Kontrolni slučajevi

- Schwarzschild M=1: ingoing EF chart at r=2, curvature contraction K=48/r^6 at r=2,1,1/2. Local NHC observer checks, not a geodesic completeness theorem. Known smooth horizon extension contrasts with unbounded scalar as r→0.
- Electromagnetic null tensor: signed quadratic contraction zero, positive observer norm nonzero. Demonstrates scalar information collision, not a spacetime singularity.
- Point vs softened charge: E(x)=x/(|x|^2+epsilon^2)^(3/2) and point limit epsilon=0 away from origin. Sampled exact field norm scales as epsilon^-4 at x=(3 epsilon/4,0,0). A different source is a distinct physical model; no uniform bound.
- Fold caustic x=a^2: J^T J=4a^2. Exact inertia at a=1/2,0,1/8. The rank check is local only. Labels +a and -a give a global collision.
- Local inviscid Burgers characteristic model t'=1, a'=0, x'=-a. Seek nonconstant polynomial invariant; initial x=a at t=0 yields x=(1-t)a. The label lift is smooth but the Eulerian derivative -1/(1-t) diverges at t=1. This is an exact toy characteristic crossing, not an entropy-solution solver.
- Reciprocal blowup control x'=x^2, q'=-xq; seek invariant. On xq=1 and x0>0, q'= -1. q can reach zero smoothly but x=1/q diverges; this is not removal of the original singularity.
- Retry unchanged unforced 3D Navier–Stokes datum with ν=1. Existing methods only; no fabricated continuum proof.

## 3. Transfer target for Navier–Stokes

Let P_N be orthogonal solenoidal Fourier projection and Π Leray projection on the periodic torus. For a Galerkin solution v_N, define the discarded interaction

R_N = (I-P_N) Π[(v_N·∇)v_N].

Then ∂_t v_N + Π[(v_N·∇)v_N] - ν Δv_N = R_N. A comparison with a smooth full solution u, e=u-v_N, gives

∂_t e - ν Δe + Π[(v_N·∇)e+(e·∇)v_N+(e·∇)e] = -R_N.

Before any breakdown, the exact error energy balance is

(1/2)d||e||_2^2/dt + ν||∇e||_2^2 = -⟨e,(e·∇)v_N⟩ - ⟨e,R_N⟩.

The DRNAS target is to discover a stronger functional controlling H^1 or a valid continuation criterion, including the omitted interaction R_N and uniformly controlling the Fourier tail and any auxiliary regularization. L^2 energy or finite-dimensional Lyapunov stability alone is not enough. The earlier 3/4-mode certificates are retained with their original scope. Current CORE does not provide a general independently checked PDE functional synthesizer; absence of such a capability must be reported UNKNOWN rather than inferred from local algebra.

## 4. Execution

Run the existing unified controller only:

    python3 drnas.py --file research/challenges/DRNAS_INFORMATION_SINGULARITY_01.json --seconds 540 --out runs/information-singularity-01

The public-entrypoint integration test checks the known controls, logs actual scoped claims and reports the original PDE verdict separately. This is a designed comparative challenge, not blind literature discovery; the solver inputs omit target polynomial formulas. No engine/module is added in this step.

## 5. Scientific countercheck

Compare against the published September 8, 2026 forced Navier–Stokes blow-up claim and the November 20, 2026 unforced blow-up preprint by Alpöge and Buckmaster. Their announced results are not assumptions of this campaign; distinguish proof claims, their verification status, forcing, domain, initial data, and admissible regularity. Do not claim that our new representation refutes them unless equivalence and the relevant bounds have been established.

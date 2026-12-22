# LAW14 — actual gradient survival before a candidate deadline

Unforced smooth full 3D NS on R³, ν>0. Let P be signed stretching,
D=||∇ω||², L=||Δω||², Z=||ω||²/2. Dissipation acts immediately;
by response time we mean when its actual amplitude νD becomes
large relative to the stretching it must oppose. No new DNS.

## Signed mechanisms and a source-weighted exact inequality

The full gradient equation is D'=N_D−2νL, where

    N_D=2Σ_k∫∂kω·[(∂k S)ω+S∂kω−(∂k u)·∇ω].

The transport-gradient term is spatial redistribution; it is not
a second dissipation. Evolving strain carries pressure Hessian via
D_tS=−(S²+Ω²)−H_p+νΔS. For near strain S_n=(I−A_R)S the
material derivative additionally carries [u·∇,I−A_R]S.
It is a signed flux through the radius-R ball in the filter,
not a new source. Use full orientation coupling from PHYSICAL13.
For a true material core, relative advective boundary flux
vanishes but the viscous boundary flux normally does not.
Those local fluxes are not recoverable from a scalar D log.

Fix any cue time s on a smooth nonzero trajectory, and set
a_D=2νL/D≥0, K(t,b)=exp(−∫_b^t a_D), N_±=(±N_D)_+,
and S_+(t)=D(s)+∫_s^t N_+. The true signed retarded solution is

    D(t)=K(t,s)D(s)+∫_s^t K(t,b)N_+(b)db−∫_s^t K(t,b)N_−(b)db.

A sharper available-stock lower bound than requiring uniform
∫_s^t a_D control uses the source-weighted loss

    Abar(t) = [∫_s^t a_D(r)(D(s)+∫_s^r N_+(b)db)dr] / S_+(t).

To prove it, put positive mass D(s) at s and mass density N_+(b)
on [s,t]. The average of the age-dependent attenuation
∫_b^t a_D over this normalized mass measure is exactly Abar,
by Fubini. Convex Jensen for exp(−x) gives

    D(t) ≥ S_+(t) exp(−Abar(t)) − ∫_s^t K(t,b)N_−(b)db.

No arbitrary memory is inserted, and the negative history
remains explicit. Abar≤∫_s^t a_D, often strictly: losses before
a source arrives cannot destroy that later positive production.
For a check, an abstract scalar stock with D(s)=1, added mass
3, and between their possible arrival times net loss factor 1/4
ends at 1 for early arrival, or 13/4 for late arrival. Both cases
have the same total positive input and calendar attenuation,
with zero negative input. The Jensen lower bound is exact for
the early case and sqrt(8) in the late case. This limiting impulse
test just verifies the stock arithmetic, not an NS field.
The lemma itself applies to smooth rates. Cauchy L/D≥D/(2Z)
gives an *upper* bound on K and does not give the needed lower
survival estimate.

## Connection to full closure, including phase delay

For independent pressure-resolved production bound U_P(t),
closure H=P−νD≤0 occurs by t if ν times the lower stock bound
exceeds U_P(t) (with H(s)>0 and continuity for a crossing).
Any near-only U_P must add the possible far contribution,
bounded by C_R Z^(3/2) at fixed physical R in FEEDBACK10.
A fall through near H alone does not determine full H.

One concrete geometric upper bound is the conditional 5/6
intense-pair coherence estimate from GEOMETRIC23, which gives

    P_+≤C K Z^(7/6)D^(1/3)+C M^(1/3) Z^(5/6)D^(1/2)+CMZ+C_R Z^(3/2).

Here K is independently measured/estimated intense-pair Hölder
seminorm in a fixed ball, M the low-vorticity cutoff. Separately
reserve νD/4 for each term. It suffices that D(t) exceeds

    max{(4CK/ν)^(3/2) Z^(7/4),
        (4CM^(1/3)/ν)^2 Z^(5/3),
        (4CM/ν)Z,
        (4C_R/ν)Z^(3/2)}.

Accordingly the source-weighted lower stock crossing this
threshold at t gives a conditional amplitude-and-deadline
law, without requiring the D maximum to have arrived or
a sign for every nonlinear channel. No uniform bound on Abar,
the negative term, or the intense-pair K is supplied by the
basic energy law. Success in a single wave does not warrant
restarting an assumed bound after future recharges. To make
the criterion universal, obtain these independently for each
relevant causal window on one trajectory or use a cumulative
positive-shortfall constraint.

Distinct observed values are suggested as archived diagnostics,
not theorem premises: the sampled 96 ratio of viscous to
nonlinear contributions to D′ rises from ~30.56% to ~61.24%
then ~80.46% (instantaneous end ~91.3%); 128 total ~81.4%.
But J_near sampled differs and the tails and postprocessing
limits prevent a spatially resolved statement. The ratios
alone neither measure Abar nor bound reload before each peak.

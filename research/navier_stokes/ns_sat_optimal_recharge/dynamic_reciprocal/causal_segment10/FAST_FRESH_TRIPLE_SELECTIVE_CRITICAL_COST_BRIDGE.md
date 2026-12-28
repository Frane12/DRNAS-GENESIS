# Fast fresh triple coherence and the selective cubic-pressure cost bridge
28 Dec 2026. **PROVED conditional two-sided physical D3 order on actual fast scale-conforming stages, and a fresh three-donor/receiver signed flux. CORE independently checked. OPEN:** a uniform upper on the original pressure-memory remainder and nonconforming stages. No simulation, no additional master budget or use of the protected 3/4 D3. The lower bound below observes dissipation that the actual flow would have to possess; it is not spent again.

## 1. Scope and actual signed flux
Same notation and same actual first-passage stages as 02c3aa4, 8624e31, d177a3a and d2ae4d8. Suppose all sufficiently late stages satisfy, for fixed 3/4<p<1,
  K_j~M_j^(2p-1), Delta_j~M_j^(1-3p), Amax_j<=C M_j K_j^2,
with uniform dimensional constants. These are explicit actual scale hypotheses, NOT derived from P_j alone. Every stage includes the full physical fluid history with internal falls/activations. Set V_j(y,s)=K_j Delta_j u(y/K_j,a_j+Delta_j s), epsilon_j=nu K_j^2 Delta_j, 0<=s<=1. Then grad V_j and L V_j norms are uniformly bounded. Use the same nonnegative bounded frequency weight m(lambda)<=lambda from 02c3aa4 with positive actual F_m(V_j)>=c0>0, where F_m(V)=-2 int <(V.grad)V,m(L)V>ds.

Freeze a smooth real even relative annulus multiplier Q=q(|k|) with values in [0,1], equal to 1 between r and H and supported between r/2 and 2H. The entire three-slot cutoff proof in d177a3a works for these smooth cutoffs: the low/high replacement operators have supports <=r or >=H and obey the same six bounds. In particular for fixed r sufficiently small and H sufficiently large,
  F_m(Q V_j)>=c0/2>0.
This is the actual signed residual of all three comparable-scale slots, not the result of evolving a filtered replacement fluid. The cutoff is smooth here so Q is also a bounded L^9 convolution operator; no use of sharp ball multipliers on L^9.

## 2. All three slots can be made genuinely fresh
For one fixed earlier record index j-h define the old heat from the same fluid u(a_(j-h)). On the current stage in normalized variables set
  O_j(s)=K_j Delta_j Q[H_(a_j+Delta_j s-a_(j-h))u(a_(j-h))](y/K_j),
where Q here denotes the corresponding physical multiplier q(|k|/K_j) when applied before rescaling. Set W_j=Q V_j-O_j, the exact fresh Duhamel part of those slots. The heat contraction and old actual A gate yield
  sup_s ||O_j(s)||_2^2 <= C K_j^5 Delta_j^2 K_j^-4 A(a_(j-h))
                           <= C 2^(-(4p-1)h).
The fixed normalized annulus implies the same bound up to constants for its two homogeneous derivative norms. Bounds for QV_j and W_j are uniform from their support and actual grad/Delta velocity controls. In the exact cubic telescoping expansion T(QV,QV,QV)-T(W,W,W), each of the three differences is O, and the other slots retain their bounded norms. Thus
  |F_m(QV_j)-F_m(W_j)|<=C 2^(-(4p-1)h/2).
Choose ONE fixed h sufficiently large: F_m(W_j)>=c0/4. This strengthens the earlier endpoint fresh migration: the positive signed transfer itself survives removal of arbitrarily old heat from EVERY participating slot, including their coherent crosses. No random phase, no assumed individual-triad sign, no discarded donor interactions in the actual equation.

For exact causal notation let ell_j=(a_j-a_(j-h))/Delta_j, F_j(y,s)=K_j Delta_j^2 N(y/K_j,a_j+Delta_j s), N=-Pi[(u.grad)u]. Then in the same scaled variables
  W_j(s)=int_(-ell_j)^s exp(-epsilon_j L(s-r)) Q F_j(r) dr.
With G_j(s,r)=exp(-epsilon_j L(s-r)) Q F_j(r), the retained flux is exactly
  -2 int_0^1 int_(-ell_j)^s int_(-ell_j)^s int_(-ell_j)^s
     <(G_j(s,r1).grad)G_j(s,r2),m(L)G_j(s,r3)> dr1 dr2 dr3 ds.
All real signed phases and time correlations appear; each Duhamel slot is sourced from full original N (not the self-equation of W). Time windows for successive j have finite overlap h+1; no additive physical cost is charged through this formula. It shows the exact last-finitely-many-record temporal memory that must be regenerated. It does NOT prove that such constructive coherence is impossible.

## 3. Exact selective physical lower cost from the positive flux
Now use the ACTUAL QV_j flux (not a supposed physical dissipative field W). By homogeneous bounds and the smooth fixed annular cutoff,
  c0/2 <= |F_m(QV_j)|
       <= C int_0^1 ||Q V_j||_infty ds
       <= C_(r,H) int_0^1 ||V_j||_9 ds.
The first inequality on the right uses the bounded grad QV and m(L)QV L2 slots; the last is smooth filter L9 boundedness and fixed-frequency Bernstein. Hence Holder on the unit time interval gives
  int_0^1 ||V_j||_9^3 ds >= c>0.
This conclusion required no uniform rescaled kinetic-energy norm, and uses no assumed L^9 bound. The original smooth prefixes have finite L^9 norms; the proof is a LOWER condition.

Write v=|V_j|. For a fixed positive a, the low region v<=2a contributes at most 2a ||V_j||_6^2 to the cube of its L^9 norm:
  ||v 1_(v<=2a)||_9^3 <= 2a ||V_j||_6^2.
On v>2a, v<=2(v-a)_+. Splitting the two nonnegative integrals and using (x+y)^(1/3)<=x^(1/3)+y^(1/3) gives
  int_0^1 ||V_j||_9^3 ds
   <= C a + 8 int_0^1 ||(v-a)_+||_9^3 ds.
Uniform ||V_j||_6 follows solely from grad V_j. Choose a>0 fixed sufficiently small, hence the second integral has a positive uniform lower bound. Scalar Sobolev applied to (v-a)_+^(3/2) gives
  ||(v-a)_+||_9^3
     <= C int_(v>a) (v-a)|grad v|^2 dy
     <= C int_(v>a) v |grad V_j|^2 dy.
Therefore int_0^1 int_(|V_j|>a) |V_j||grad V_j|^2 dy ds>=c. This argument isolates the true large-speed local gradient of the full velocity, not a projected synthetic high-speed field.

Return to physical coordinates y=K_j x, t=a_j+Delta_j s. If D3=nu int |u|(|grad u|^2+|grad |u||^2) dx, then
  int_(I_j) D3_(|u|>a/(K_j Delta_j)) dt >= c nu/(K_j^4 Delta_j^2)
      >= c nu M_j^(2-2p).                                            (A)
In particular the selective region is |u|>a/(K_j Delta_j)~M_j^p. The coordinate calculation is exact: v|grad_y V|^2 dy ds=K_j^4 Delta_j^2 |u||grad_x u|^2 dx dt. No use of any allocated master dissipation to obtain a lower bound.

The actual Agmon bound gives ||u||_infty<=C Z^(1/4) A^(1/4)<=C M_j^p and actual int Z<=2M_j Delta_j<=C M_j^(2-3p). As |grad |u||^2<=|grad u|^2,
  int_(I_j) D3 dt <=2nu sup||u||_infty int_(I_j) Z dt <= C nu M_j^(2-2p).
Combining this upper with (A) proves the **two-sided order** of true D3 on every gated fast stage, with the lower order borne by high velocities alone. Moreover (A) and the same sup-velocity estimate give
  int_(I_j) int_(|u|>a/(K_j Delta_j)) |grad u|^2 dx dt >= c M_j^(2-3p).
In other words, a fixed nonzero fraction (up to uniform constants) of the physical ordinary kinetic dissipation time action on a fast stage occurs at speeds of order M^p. That ordinary cost still sums geometrically. The extra speed factor is now quantitatively identified, not presumed to be a new energy reservoir.

For p=7/8: per-stage ordinary action order M^(-5/8), selective cubic dissipation order nu M^(1/4). For fixed p<1 the latter grows with the record. A varying p_j->1 must retain the actual factors rather than replace them with a fixed positive exponent; the rescaled viscosity need not vanish in that limit. The earlier uniform annular regeneration lower bound applies without these fast scale gates, but not this improved power.

## 4. Bridge to the SAME archived original selective pressure ledger
Use exactly the original physical h(t)=h0(M(t)/Z0)^(1/4), w(t)=1/(1+log(M/Z0)), S_h,J_h,D_{3,h},P_h of f1409357, not a new speed threshold storage on a second balance. Since M(t)<=2M_j through I_j and p>3/4, the actual large-speed threshold a/(K_j Delta_j)>=c M_j^p eventually exceeds 2h(t) everywhere. The proved D_{3,h}>=D3_(s>2h)/4 gives
  int_(I_j) w D_{3,h} dt >= c nu M_j^(2-2p)/(1+(j+1)log2).
This is a lower condition on the original selective D3 term, not to be added to its older annular lower condition. The original exact identity is
  d(w S_h)+w D_{3,h}dt+dB_mem=w P_h dt,
  dB_mem=[w^2 S_h+wh J_h/4]dlog M.
All previous disjoint pressure sectors (including low output, low and extreme donors, paid old heat and far spatial parts) in 8a1c8e used finite actual time integral bounds; preserve their original partition. Write P_h=P_paid+P_remaining with int w|P_paid|<=C on complete prefixes. Then on actual full history
  int_0^(b_N) w P_remaining dt - B_mem([0,b_N])
       = [w S_h]_0^(b_N)+int_0^(b_N) w D_{3,h}dt-int_0^(b_N)w P_paid dt
       >= c nu sum_(gated j<=N) M_j^(2-2p)/(1+(j+1)log2)-C.
Endpoint nonnegativity is the only dropped storage sign; every off-record episode and memory derivative remains. This is a new common **necessary power-law rate** linking the fresh signed spectral triads to the actual high-speed HH pressure and record-migration remainder. It is much stronger than a harmonic fixed-cost necessity on a full fixed-p gated history. It is NOT an upper bound and does not create pressure or dissipation twice.

## 5. CORE scope and obstruction
CORE independently checked all-slot cutoffs, smooth (not sharp) L9 filter boundedness, the exact old/fresh cross-decay, rescaling factors, selective high-speed Sobolev, two-sided physical D3 order and original weighted pressure-memory sign. Existing geometric small-mass fast models still satisfy the ordinary kinetic budget, and no implication from P alone to the full actual gates has appeared. An integrated upper for the original signed remaining pressure minus record memory growing strictly slower than the displayed power rate on a full fast chain would contradict that chain, but such an upper has not been proved. A positive signed fresh cubic action need not be paid by a newly named independent reservoir. Need the dynamical pressure/phase response of the same fluid, including nonconforming stages and p near 1. The proof does not declare any universal negative pressure or monotone self-braking. Global regularity OPEN; embargo remains.

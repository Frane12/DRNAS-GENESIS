# Nepovratni smjer, prigušeni potpisani povrat i egzaktni visoki prag

Puna neforsirana 3DNS na glatkim prefiksima R³. Nastavak f398110 (međurekordni prag) i 7ad79c5 (reverzibilni skew par). Dvije nove egzaktnosti: irreverzibilna difuzija smjera ima dvije fizičke komponente; visoki prag uklanja neaktivne izvore i računa stvarni gubitak samo jednom. Globalna dovoljna gornja ograda i dalje OPEN. Bez trošenja 3/4 D3.

## 1. Čista rotacija vrtložne osi i potpuna radijalna jednadžba

A=grad u, S=sym A, omega=curl u, m=|omega|², r=|A|, P=omega·S omega, q=tr A², H=D²p, -Delta p=q. Freeze lambda=lambda'_j, r<=lambda na kasnim rekordima. d=r²+lambda², beta=d^(-3/2), c=sqrt(2)/3. G=beta(P,cq omega) i h=|G|. L=D_t−nu Delta. Prethodno L G=J(omega)G+Rrem, J=[[0,b^T],[-b,0]], b=omega/sqrt(2). J^T=-J.

Dodatno, tangentni dio stvarnog S omega (tilt vrtložnosti) ima eksplicitni antisimetrični generator na posljednje tri komponente, za m>0:
K=(S omega tensor omega − omega tensor S omega)/m, alpha=P/m.
K omega=S omega−alpha omega. K^T=−K, ||K||<=2||S||, na omega=0 definirati K=0; K G_v=0 tamo, proizvod se kontinuirano proširi. To je rotacija smjera, ne neovisni energetski izvor; alpha G_v ostaje. Možemo ili zadržati K u Rrem ili ga egzaktno pridružiti J, u oba slučaja radijalni potpis isti. Na glatkom prefiksu ograničeni mjerljivi skew potencijal može se uključiti u vektorski propagator; max-princip norme slijedi energijskim/Kato argumentom bez zahtjeva glatkoće K kroz nule. Nije potrebno dijeliti omega u sljedećoj scalar formule.

Za delta>0 s_delta=sqrt(|G|²+delta²)>0. Bez aproksimacije, L s_delta = f_delta − k_delta s_delta, gdje
f_delta=G·Rrem/s_delta=G·Rcal_G/s_delta,
k_delta=nu sum_{a=1}^3 [|partial_a G|²/s_delta²−(G·partial_a G)²/s_delta^4]>=0.       (1)
J i K daju točno nulti radijalni rad. Ovaj k_delta nije dodatna materijalna disipacija; to je stvarni chain-rule dio iste nelinearne opservable. Gubitak se NE zbraja s viskoznim budžetom kao dodatna rezerva. Puna izvorna viskozna reakcija unutar Rrem ostaje.

Na h>0 nužna je m>0. Definiraj n_omega=omega/|omega|, a=G_0/h, b_long=c beta q |omega|/h (potpisan q), a²+b_long²=1. Smjer G/h=(a,b_long n_omega). Zato egzaktno
|partial_i(G/h)|²=(a partial_i b_long−b_long partial_i a)²+b_long²|partial_i n_omega|².    (2)
Prvi je stvarna promjena relativne orijentacije P i q|omega|, drugi stvarna promjena prostorne vrtložne osi. U oba se sumiraju sve tri derivacijske osi. Za stabilnu numeriku D_i=partial_i G, Dh_i=G·D_i/h:
k_delta s_delta = nu sum_i [h²/s_delta*((a∂b_long−b_long∂a)²+b_long²|∂n_omega|²)+delta²/s_delta³*(Dh_i)²].   (3)
Na h=0 izvorna (1) vrijedi bez dijeljenja: k_delta s_delta=nu sum |D_i|²/delta. (3) se upotrebljava samo gdje h>0; nedefinirani zero kanal je posebno označen. Treći član je radijalni REGULARIZACIJSKI dio, ne treba ga predstavljati kao fizički gubitak smjera u delta→0. Na h>0 delta→0 daje k=nu sum |partial G/h|². Ovo razdvaja nepovratnu prostornu difuziju smjerova od reverzibilne rotacije iz 7ad79c5.

## 2. Puni potpisani preostali tlak u radijalnom računu

Razdvoji geo=DG[-A²], pressure=DG[-H], vis=−nu sum D²G[∂A,∂A]. U pressure je J_P=(b·G_v,0) iz izotropnog H, u geometry J_q=(0,−bG_0) iz −3P/2 u Lq. Oduzmi J_P i J_q od pripadnih kanala, ne od u. Tako f_delta ima egzaktno tri potpisane komponente f_geo + f_pres + f_vis; nulti zbroj odvojenog skew para provjerava se algebrajski.

H_dev=H+(q/3)I, tracefree. Budući da pressure ne djeluje na curl, a S:H=A:H, preostali pressure rad je točno H_dev:Theta_delta, gdje
Theta_delta = [−beta² P(omega tensor omega−m I/3)+(3 |G|²/d−2c² beta² q m) S]/s_delta.     (4)
Theta tracefree, sve osi; nijedan pressure kanal nije neovisan od ostalih. ||Theta||<=C r²/lambda³ jer |G|/s_delta<=1, beta|P|<=h, c beta |q|sqrt(m)<=h, r<=lambda. Nema singularne podjele pri h=0.

Za bilo koji fiksni konačni receiver i vrijeme, s<t neka W(s,y) bude nenegativna stvarna adjungirana jezgra (po potrebi s high gate ispod). Potpisani pressure input je integral H_dev:(W Theta). Na R³ Fourier simbol za H_dev iz q je (I/3−k tensor k/|k|²) qhat, norma sqrt(2/3). Zato u L²
integral H_dev:(W Theta) = integral H_dev:Pi_H(W Theta),
|...| <= sqrt(2/3) ||q||₂ ||Pi_H(W Theta)||₂,                   (5)
Pi_H je ortogonalna projekcija simetričnog tracefree tenzora na jednodimenzionalnu Hessian-kompatibilnu liniju za svaki k!=0. Precizno: E(k)=sqrt(3/2)(I/3−k⊗k/|k|²), Pi_H T=(E:T)E. Nula k je zanemariva na R³. (5) zadržava stvarni zajednički receiver, ne maksimum tlaka i odziva zasebno. Za s<t W je L² dominiran Nash kernelom, Theta bounded, pa pairing smislen; L² kernel bound (nu age)^(-3/4) integrabilan uz glatki prefiks. Ipak nije dokazan size Pi_H(W Theta) dovoljno nizak; ovo je precizna pressure meta, ne pozitivni sign theorem.

## 3. Egzaktni prigušeni propagator i manji high-gate target

Na fiksnom glatkom rekordu, k_delta>=0, neka U^kill_delta(t,s) bude scalar propagator L+k_delta. Pozitivan, dominiran običnim U; max-princip i Nash dominacija. Iz (1) imamo EGZAKTNO
s_delta(t) = U^kill_delta(t,t_j) s_delta(t_j)+integral U^kill_delta(t,s) f_delta(s) ds.   (6)
Feynman-Kac interpretacija je stvarno preživljavanje opservable pod gubitkom smjera, ne nova viskoznost fluida. Želi li se proći kroz više rekorda, uzmi delta_j=delta0/64^j, pa s_{j+1,delta}=a_{j,delta} s_{j,delta}, a_{j,delta}=sqrt(a_j² h_j²+delta_{j+1}²)/sqrt(h_j²+delta_j²) u [1/64,Q0]. Stvarni jump; u ne mijenjamo. Jednak kernel dominance s oba prigušivača: starost, skokovi i sada angular killing, bez ponavljanja troška.

Uvedi deterministički prag A_j=C0 g(j)^3/R_j³, g>=1 nedekrementirajući sa sum 1/g=infty. C0>0 proizvoljan fiksni konstantni. A_{j+1}>=A_j/8>Q0 A_j. Definiraj z_delta=(s_delta−A_j)_+.
Uz glatku konveksnu aproksimaciju positive part i chain rule, u distribucijama
**(L+k_delta) z_delta <= 1_{s_delta>A_j}(f_delta−A_j k_delta).**      (7)
Dokaz: L phi(s)=phi'(s)Ls−nu phi''(s)|grad s|²; phi convex. k phi−k s phi' =−k A_j na s>A_j, nula ispod, limit od glatkih aproksimacija s derivative0 na s=A_j. Dodatni level-boundary gubitak ima nepozitivan predznak; ne dodajemo ga kao nov izvor. Na aktivnom skupu k s = k z + k A_j; (7) ga dijeli točno jednom. Na prijelazu z_{j+1,delta}<=a_{j,delta} z_{j,delta} jer A_{j+1}>=Q0 A_j>=a_delta A_j.

Dakle umjesto ograde cijelog signed radial inputa, dovoljno je ograditi samo
C^gate_{j,delta}=sup_{t,x}[integral_{t_j}^t U^kill_delta(t,s) 1_{s_delta>A_j}(f_delta−A_j k_delta) ds]_+.
Neka C^gate_j=liminf_{delta0↓0} C^gate_{j,delta}. Na svakom fiksnom rekordu s_delta->h uniformno; max princip daje
sup_{I_j}(h−A_j)_+ <= ||(h(t_j)−A_j)_+||∞+C^gate_j.
Prijelaz contract Q0. Ovo vrijedi bez neprovjerenog limita singularnog kill kernela; liminf se uzima tek nakon pojedinačnog uniformnog convergence s_delta. Prethodni S_j>=c X_j^-3 iz ff9053b ostaje. Ako za sve kasne j C^gate_j<=C1 g(j)^3/R_j³, tada nakon množenja R_j³ višak ima konvoluciju s rho=8Q0<1; g monotono, pa R_j³ sup excess <=C2 g(j)^3. Dodaj R_j³ A_j=C0 g(j)^3; slijedi X_j/R_j>=c3/g(j), kontradikcija ordinary finite energy. Stoga **gornja ograda C^gate_j=O(j³ log³ j/R_j³) dovoljna je za SVE grane** (g=(1+j)log(2+j)). U odnosu na C_j iz f398110, ima samo aktivne visoke lokacije, stvarni killing i baseline sink, bez zbrajanja neaktivnih izvora. Nema tvrdnje C^gate<=stari C za sve slučajeve jer signed negativni izvori mogu biti različito prigušeni.

Jednostavan countertest monotonosti signed response: U^kill<=U vrijedi samo na nenegativnim izvorima; ako positive +1 ima survival .9, negative −.9 ima survival .1, neto with kill .81 > .1 bez kill. Zato se na istom receiveru odvojeno prati M^+,M^- s oba operatora. M^±_kill<=M^±_no-kill, ali razlika nema univerzalni poredak. Ne proglašavamo automatsko samokočenje.

Gornja (7) target precizno je fizički: kontrolirati zajedničku geometry + Hessian-compatible pressure (4),(5) + stvarni vis chain, na mjestima gdje G već premašuje kritični level, s negativnim baseline gubitkom i istoj kernel povijesti. Skup h>A_j zahtijeva r>=c lambda A_j^(1/3); iz integral r²=2Z slijedi volumen <=C Z/(lambda² A_j^(2/3)). Mala mjera sama nije dovoljna jer receiver kernel može biti koncentriran baš tamo. Bez dokaza stvarne upper C^gate ili odgovarajuće blokovske verzije, otvoren ostaje isti globalni problem.

## 4. NEMESIS: puni fizički radialni loss, isti perturbirani 3D fluid

Same full oblique field and Fourier solver as 7ad79c5: orthonormal e1,e2,e3; three independent physical phase coordinates X,Y,Z, nu=1e−5 or a separate nu=.005 evolution, eps=.002, no forcing/no reinjection. N=12×96×12, Q=18×144×18, dt=.02 and dt=.01 on base low-viscosity state. Same U, full Leray velocity, exact pressure Poisson, all derivative axes, Galerkin e split explicitly. The previous spatial native control still applies to these identical base velocities. First-hit records are discrete nodes. For numerical conditioning G is multiplied by one constant lambda0³ (not changing physical velocity or reaction). In numerical metadata delta0 applies to this scaled G and delta_j=delta0/64^j; physically divide by lambda0³. lambda0=1.068235852282655e19 in base case. True scale remains far below grid. No continuum certification is claimed.

Compute DG, D²G analytically, full physical Rgeo/Rpress/Rvis, remove the paired reversible q/P exchange separately from geometry and pressure, then contract with G/s_delta. Compute exact regularized vis direction loss (1),(3) via stable orthogonal decomposition: for each dG, project onto true (unregularized) unit G and omega direction; split mixing P/q|omega| vs omega direction vs radial regularization, and zero channel; compare to both the direct Hessian formula and full tangent formula. This split is at the same nodes of the same velocity state. The signed pressure response includes the entire compatible H_dev, not independently bounded in the numerical solver. Full chain residual e stays separate.

Independently replay scalar per-record signed geometric, pressure and vis source, combined positive+negative envelopes, shared passive and e, through the same positive upwind+central-diffusion SSPRK2 observer and exact regularization jump multipliers s_new/s_old. Killed observer multiplies by exp(-k_delta*dt/2) before/after each substep, using endpoint interpolated k_delta. No-kill comparison holds *all* source values and same actual jump multipliers fixed, without artificially changing the fluid, and is only a counterfactual diagnostic. Check both M^± decrease under killed operator, and sum of signed channels equals M+−M−. At receiver maximizing actual s_delta, compare K+ and K− attenuation, actual reconstruction discrepancy, and actual local loss decomposition. Upwind diffusion and splitting/endpoint regularization error not certified; true fields are unchanged. Forcing and operator splitting not exact continuum Duhamel; observer errors reported.

Reproduce:
```
python radial_replay.py --out primary.json
python radial_replay.py --dt .01 --out half.json
python radial_replay.py --delta0 .01 --J 3 --out delta.json
python radial_replay.py --nu .005 --J 3 --T 7 --out visc.json
python gated_replay.py --out gate.json
```

| completed record | dt | hit t | Z/Z0 | positive attenuation | negative attenuation | killed/unkilled signed | geometry | pressure | viscosity |
|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 1 | 0.02 (δ=0.001) | 1.3 | 2.0137174 | 6.436764e-09 | 1.655934e-08 | 0.999999994 | 7.8256563 | -0.0258248 | -3.8050815e-07 |
| 2 | 0.02 (δ=0.001) | 2.24 | 4.0086712 | 7.749246e-09 | 2.280843e-08 | 0.999999992 | 0.21681888 | -0.0039912551 | -6.6982535e-08 |
| 3 | 0.02 (δ=0.001) | 3.42 | 8.0066484 | 5.355386e-07 | 8.554616e-07 | 0.999999465 | 0.0057720329 | -0.00059272054 | -3.7442015e-08 |
| 4 | 0.02 (δ=0.001) | 5.02 | 16.059433 | 0.0005235682 | 0.003093956 | 0.999477963 | 0.00021488253 | -0.00011466734 | -5.029818e-08 |
| 1 | 0.01 (δ=0.001) | 1.3 | 2.0137174 | 6.564187e-09 | 4.777229e-08 | 0.999999993 | 7.8567035 | -0.025875952 | -3.8077365e-07 |
| 2 | 0.01 (δ=0.001) | 2.24 | 4.0086712 | 7.773369e-09 | 2.759637e-08 | 0.999999992 | 0.21751149 | -0.0039917966 | -6.699612e-08 |
| 3 | 0.01 (δ=0.001) | 3.42 | 8.0066485 | 5.359597e-07 | 1.335265e-06 | 0.999999465 | 0.0057853424 | -0.0005926629 | -3.7446788e-08 |
| 4 | 0.01 (δ=0.001) | 5.02 | 16.059434 | 0.0005317504 | 0.004449897 | 0.999469458 | 0.00021493345 | -0.00011465658 | -5.0292881e-08 |
| 1 | 0.02 (δ=0.01) | 1.3 | 2.0137174 | 6.447278e-09 | 1.743513e-08 | 0.999999994 | 7.8256809 | -0.025824807 | -3.8049621e-07 |
| 2 | 0.02 (δ=0.01) | 2.24 | 4.0086712 | 7.612284e-09 | 2.319504e-08 | 0.999999992 | 0.21683182 | -0.0039912692 | -6.6980609e-08 |
| 3 | 0.02 (δ=0.01) | 3.42 | 8.0066484 | 4.794883e-07 | 6.17437e-07 | 0.999999521 | 0.0057723264 | -0.0005927205 | -3.7438851e-08 |

Base low-viscosity fourth record: true signed radial pressure term at peak receiver -0.0001146673 vs geometry +0.0002148825 (scaled by common lambda0³); pressure opposes about 53.37% of remaining positive geometry in this observer, viscosity chain is small and negative. Actual angular loss attenuates only ~0.0524% of positive source envelope, and ~0.309% negative envelope; dt/2 gives +0.0532%, negative 0.445%. Negative envelope tiny relative to positive in early records and sensitive to discretization, not claimed converged. Same-receiver signed response ratio ~0.99948 (kill alone not major braking here). This is not a continuous sign theorem; same-receiver radial reconstruction error at fourth ~18.4%, global ~28.3%, existing spatial velocity control near fourth enstrophy ratio differs due comparable but not same hit node. First 3 receiver errors under 1%. Receiver pointwise loss mostly P/q mixing, >99% on all first four hits at this receiver, rather than actual tilt of omega. Spatial mean loss may differ and is sensitive to regularization near zeros: delta=.01 increases radial regularization portion. No delta→0 continuum convergence claimed.

Separate more viscous evolution (nu=.005, same original velocity): two complete doublings by t=3.0; sampled ratio peaks 4.21377 at t=3.5 and falls to 1.35836 at t=7.0 (no third hit in measured window). This is a different physical path, not artificial damping of the low-nu trajectory.

| t | Z/Z0 | positive attenuation | negative attenuation | signed ratio | receiver error % |
|--:|--:|--:|--:|--:|--:|
| 1.4 | 2.002877 | 3.422635e-05 | 0.00183732 | 0.99996992 | 2.3408 |
| 3 | 4.0139688 | 0.01437127 | 0.2105596 | 0.99050919 | 1.0345 |
| 3.5 | 4.2137661 | 0.04264944 | 0.2434717 | 0.97584371 | 0.52878 |
| 4 | 4.0852288 | 0.1274761 | 0.2647358 | 0.91142519 | 25.598 |
| 5 | 3.1237842 | 0.3532245 | 0.49133 | 0.70222675 | 47.146 |
| 6 | 2.0324951 | 0.5217984 | 0.6067663 | 0.53696097 | 56.723 |
| 7 | 1.358357 | 0.5903132 | 0.7236311 | 0.50161015 | 60.007 |

At second hit, positive loss ~1.44%, negative ~21.1%, actual observer net ~0.99 of unkilled; near t=3.5 positive ~4.26%, negative ~24.35%. Later values grow as field decays but observation error grows >25% (t=4) and ~60% (t=7): explicitly REFINE. This demonstrates that killing of both signs is physical and can't be assumed to lower net by same percentage, not that angular loss alone caused reversal. All ordinary kinetic enstrophy dynamics are separately in native solver.

## 5. High-gate finite diagnostic

Use diagnostic level A_j=.1/8^j in lambda0³-scaled units (not the true global target threshold, much smaller than it for this test). Same physical velocity and both radial observers. Independently propagate the six high-gated channels including passive, geo, pressure, vis, e and negative A_j*k_delta. Exact active mask computed from actual s_delta, same physical jump factor a_delta; (7) is continuum upper, no forced reset. The finite observer with operator splitting and upwind interpolation may under-estimate the true excess near discontinuous mask; this is explicitly measured below. No numerical certification of the gate upper. At terminal nodes the active fraction drops to zero before fourth end; the true scaled level is consistent with the previously derived exact threshold contraction.

| record completed | t | scaled level | active fraction | actual max excess | finite upper violation sup |
|--:|--:|--:|--:|--:|--:|
| 1 | 1.3 | 0.1 | 0.79513889 | 7.7773639 | 0.90893065 |
| 2 | 2.24 | 0.0125 | 0.62482853 | 0.20184613 | 0.025116437 |
| 3 | 3.42 | 0.0015625 | 0.31940158 | 0.0036711572 | 0 |
| 4 | 5.02 | 0.0001953125 | 0 | 0 | 0 |

First two discrete gate upper tests have nonzero violation (observer error, not a counterexample to continuum (7)); at third and fourth hit violations zero, but no guarantee other times. Must refine positive observer with sharp high-level interface if claiming certified numerical upper. The exact calculus (7) stands separately from numerical observer. Global gate threshold required by theorem is only a sufficient condition; not inferred from four records.

PASS full chain reaction accounting, direction loss split, regularized identity, and positive-envelope domination at all recorded states. REFINE observer absolute and sharp gate error, continuum scale, and all-branch high-gate signed source upper. All asymptotic statements separate from finite periodic controls, 3/4 D3 untouched.

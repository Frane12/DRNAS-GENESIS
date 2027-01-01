# Obnova poravnanja: ista materija, devijatorski tlak i migrirajući selektor

2027-01-01. Nastavak f4c036aa (THREE_AXIS_JOINT_CLOCK_GEOMETRY_DEFICIT.md, posebno §6). **GLOBAL REGULARITY OPEN; ¾D₃ netaknuto.** Egzaktni potpisani materijalni račun i dodatna gornja ograda neposredne tlačne obnove. Numerika: puna neforsirana oblique 3DNS periodička Galerkin evolucija, isti tlak, stvarne čestice u neovisnoj Lagrangian kontroli. Ne poistovjećujemo finite periodički test s R³ dokazom.

## 1. Tri različite veličine, isti fizički gradijent

A=∇u, S=sym A, Ω=skew A, ω=curl u, m=|ω|², P=ω·Sω, q=tr A², H=∇²p, −Δp=q. Definiraj f=τ log tr exp(S/τ), ρ=exp(S/τ)/tr exp(S/τ), τ>0 fiksan kroz oba rekorda. B=m f je raspoloživo glatko idealno rastezanje, F=B−P je glatki manjak. Za λ=λ_max(S), B₀=mλ, 0≤B−B₀≤mτ log3, F≥0. Sve definicije vrijede na nulama ω i sudarima svojstvenih vrijednosti. Nema biranja lab osi. B i F NISU nove fizičke energije.

Puna L=∂t+u·∇−νΔ jednadžba:

LP=|Sω|² −ω·Hω −2ν Σ_i [w_i·S w_i+2w_i·B_iω],
LB=2fP−mρ:(S²+Ω²)−mρ:H −2νf Σ_i |w_i|²−νm Σ_i D²f[B_i,B_i]−4νΣ_i(w_i·ω)(ρ:B_i),

B_i=∂_iS, w_i=∂_iω. Subtrakcija LB−LP točno daje (10) iz f4c036aa. Nelinearna viskoznost opservable i fizička difuzija νΔ(P,B) nisu dva neovisna budžeta; sume proizlaze iz istog L. Polje u evoluira po punom NS.

Za pozitivnu glatku težinu W (ili nenegativnu s B_W>0) označi P_W=∫WP, B_W=∫WB, F_W=B_W−P_W, η_W=P_W/B_W. η_W je relativna učinkovitost raspoloživog rastezanja; NIJE η_j globalnog maksimum-sata iz §4 f4c036aa. Može biti negativna na drugim poljima.

Za X=P ili B, R_X=LX:
d/dt X_W=∫W R_X −ν∫∇W·∇X +∫(D_t W)X.   (1)
Prvi kanal sadrži punu lokalnu geometriju, Hessian tlaka i tri potpisane nelinearne viskozne komponente. Drugi je stvarni viskozni rubni tok glatke zone (integriranje po dijelovima), treći je promjena odabira zone u odnosu na isti fluid. Za materijalnu težinu D_t W=0, treći kanal je nula.

U svim tim kanalima K egzaktno vrijedi
η'_W = Σ_K (P'_K−η_W B'_K)/B_W
      = Σ_K [−F'_K/B_W+(1−η_W) B'_K/B_W].   (2)

Drugi red važno razlikuje stvaran popravak APSOLUTNOG manjka od promjene idealne baze. Negativan η'_W ne znači nužno P'_W<0. Za materijalnu težinu, X_W=∫W₀(a) X(t,Φ_t(a))da jer incompressible flow Φ ima Jacobian 1. To je osnova neovisne Lagrangian kontrole. Za selektor W(t,x) koji slijedi velike pozitivne P, treći kanal (1) predstavlja stvarno prebacivanje težine, može poboljšati ili pogoršati η_W bez poboljšanja iste materije. Nije nužno fizički prijenos energije između čestica.

## 2. Pritisak: apsolutni popravak nasuprot nazivniku

C_H=H:(ω⊗ω−mρ) je direktna pressure promjena F (negativna je smanjenje manjka). Receiver je tracefree. Stoga izotropni Hessian H_iso=−qI/3 daje P'_iso=B'_iso=m q/3 i F'_iso=0 egzaktno. ALI po (2) relativnom η_W daje

η'_iso=(1−η_W)∫W m q/(3B_W),                  (3)

koji može imati oba predznaka. Izotropni tlak, dakle, ne popravlja neposredno apsolutni manjak, ali mijenja nazivnik i buduću fiziku; prethodna tvrdnja se ne smije nekritički proširiti na relativni omjer.

Za donorsku particiju χ_l≥0, Σχ_l=1 iz istog fluida: H_l=∇²(−Δ)⁻¹(χ_l q), ΣH_l=H. U periodičkom Poissonu svaki masked mean izostavljen je u k=0, suma isto H. U devijatorskom dijelu H_l−tr(H_l)I/3 sa stvarnim istim W, X, η: apsolutni popravak iz l je ∫W H_l: (mρ−ω⊗ω); relativni pressure kanal je ∫W H_{l,dev}:(η_W mρ−ω⊗ω)/B_W. Njihova suma nije isti broj; nijedan pressure donor nije uklonjen ili mijenjan u samom NS. Ovo je trenutna eliptička podjela, ne vrijeme putovanja tlaka ni dokaz materijalnog dotoka.

## 3. Egzaktni trošak direktnog tlačnog popravka, bez spektralnog jaza

Nova algebra. Za m>0 neka n=ω/|ω|. Iz logρ=(S−fI)/τ, f−n·Sn=F/(m), slijedi −nᵀ logρ n=F/(mτ). ρ je pozitivna gustoća trρ=1. Skalarna Jensen za eigenvalue weights n_i² i −log daje 1−nᵀρ n≤−log(nᵀρ n)≤F/(mτ). Kako trρ²≤1,

|ω⊗ω−mρ|_F² = m²[1+trρ²−2nᵀρn] ≤ 2mF/τ.   (4)

Za m=0 oba polja su nula pa (4) vrijedi bez dijeljenja. Nema inverznog strain eigenvalue gap, pa preživljava sudare i nule; τ>0 ostaje u cijeni. Iz Cauchy, uz puni H_dev,
|C_H|≤|H_dev| sqrt(2mF/τ).

Zajednički isti receiver W≥0, Π_W=∫W m|H_dev|², D_W=∫WF:
|∫W C_H|²≤(2/τ) D_W Π_W.                    (5)

Ako Δ_H=∫_I [−∫W C_H]_+ dt predstavlja kumulativni pozitivni direktni tlačni repair, onda
∫_I Π_W dt ≥ τ Δ_H²/(2∫_I D_W dt)             (6)
kad je nazivnik pozitivan; kad je nula repair je nula. Sve je na istom fluidu i istim receiverima. Ovo je donja ograda *tlačnog napora*, NE nova disipacija ili obični kinetički trošak. Posebno se može spojiti sa starom Hessian-kompatibilnom projekcijom jer Σ pressure izvori dolaze iz istog q. Za relativni kanal prvo razdijeli (2), a tek onda (5); ne smije se cijeli η'_H poistovjetiti s −F'_H/B_W. Ni (6) ne daje samo po sebi sumabilnost Π_W, niti zabranjuje trajnu obnovu drugom geometrijom.

100000 neovisnih numerical matrix/temperature kontrola (τ=.01,.075,.15,1,10) provjerilo (4), tracefree kontrakciju i (5). Univerzalnost daje gornji dokaz, ne nasumična enumeracija.

## 4. Numerička metodologija i strogost materijalnog praćenja

Puna oblique 3D evolucija kao f4c036aa: e1=(1,1,1)/√3, e2=(1,−1,0)/√2, e3=(1,1,−2)/√6, fizičke frekvencije sqrt(3),sqrt(2),sqrt(6); početno u=(sin Y+εcos Z, ε(sin X)+ε sin Z, sin X), solenoidalni, ν=1e−5. Isti stvarni RK4 dealiased Leray solver, puni Poisson. Početak **prvi sampled doseg** 2 Z0, potom dva uzastopna rekorda; nema resetiranja ni brzine ni materijalnog receivera između njih. ε=.002 i .15, dt=.02,.01, N=[12,96,12] i [18,128,18], proširene Q=3N/2, τ=.15 i .075. Svi fizički gradijenti po sve tri osi.

Materijalni receiver u startu identičan pomičnom: h=projekcija_L[2.5(P/rms(P)−.75)], W=logistic h, rms=sqrt(mean P²+1e−24). To je glatka težina visoke pozitivne proizvodnje, ne tvrdnja da pratimo točno globalni maksimum. Pomični selector W_s se ponovno izračuna na svakom čvoru stvarnog polja. Njegov vremenski i prostorni izvod izračunati iz stvarnog P_t, rms_t i istog linearnog Fourier filtra. Materijalni observer nosi početni h kao pasivni logit zajedno s dva druga početna logits cos X,cos Z; svi se advektiraju proizvodom iste pune brzine (dealiased Galerkin). W_m=logistic h_m. Tri donor težine čine (1−W_m) softmax(logit1,logit2,0), tako su sve četiri pozitivne i njihov zbroj identičan 1. Na početku W_s=W_m točno, bez rezanja polja.

Materijalni logit je konačni Galerkin observer, pa njegov residual R_m=D_t W_m računamo eksplicitno. U (1) za njega dodatni kanal predstavlja NUMERIČKI mask transport residual, ne fizičku obnovu. Za stvarni egzaktni W* iz iste početne težine, razlika zadovoljava D_t(W_m−W*)=R_m, pa ||W_m−W*||_p≤∫||R_m||_p (1≤p≤∞) na glatkom prefixu. Uz Cauchy, |η_m−η_*|≤||W_m−W*||₂ ||P−η_*B||₂ / B_m. Sampled max R_m nije certified kontinuumska ograda, pa ne smijemo tvrditi da mala integrirana kontribucija dokazuje točno materijalno praćenje. Zato neovisno integriramo RK4 trajektorije svih Q grid čestica, s fiksnom početnom težinom W₀, periodic cubic/quintic interpolation istih polja. Čestice NIKADA ne mijenjaju težine. Lagrangian kontrola koristi direktnu materialnu derivaciju PBder(−A²−H+νΔA+E_A): puna viskoznost uz česticu, umjesto odvojene chain/diffusion boundary razdiobe. Obje metode zbroje isto u kontinuumskom limitu. Interpolacija polja i vremena ostaje numerička, ne strogo certificirana.

Masked Poisson H_l računa svaku od četiri source zone na istoj mreži, dijeli dev i iso, i provjerava Σ H_l=H. Gradijentni Galerkin residual E_A iz pune velocity equation dodaje se jednom posebno u lokalni PBder(E_A); ne interpretira se fizički. Spatial quadrature (posebno F_τ, W) ne mora imati roundoff zatvaranje. Integral u vremenu je trapez, prvi hit je prvi vremenski čvor (ne egzaktni event); dt/2 ili N refinement može pomaknuti hit.

Reproduce:
```
python pressure_effort_audit.py
python alignment_zones.py --out base.json
python alignment_zones.py --eps .15 --out pert.json
python alignment_zones.py --eps .15 --dt .01 --out pert_half.json
python alignment_zones.py --eps .15 --N 18 128 18 --out pert_spatial.json
python alignment_zones.py --eps .15 --tau .075 --out pert_tau.json
python particle_reference.py --out part_pert.json
python particle_reference.py --dt .01 --out part_half.json
python particle_reference.py --N 18 128 18 --out part_spatial.json
python particle_reference.py --order 5 --out part_order5.json
```

## 5. Rezultati: dva uzastopna rekorda, 10 Eulerian i 8 Lagrangian completed controls

| pokus | rekord | t | Z/Z0 | η materija start→end | η selector start→end | novododana težina (% B_selector) | selector membership Δη |
|--|--:|--:|--:|--:|--:|--:|--:|
| base | 2 | 2.24 | 4.008671 | 0.35763→0.16796 | 0.35763→0.16796 | 0.110 | 0.000003 |
| base | 3 | 3.42 | 8.006648 | 0.16796→0.08078 | 0.16796→0.08079 | 0.284 | 0.000006 |
| pert | 2 | 2.16 | 4.036275 | 0.39727→0.17848 | 0.39727→0.19337 | 4.863 | 0.014762 |
| pert | 3 | 3.18 | 8.071886 | 0.17848→0.09625 | 0.19337→0.12450 | 8.721 | 0.020953 |
| pert_half | 2 | 2.15 | 4.007243 | 0.39727→0.17992 | 0.39727→0.19466 | 4.815 | 0.014565 |
| pert_half | 3 | 3.17 | 8.018103 | 0.17992→0.09662 | 0.19466→0.12464 | 8.664 | 0.020867 |
| pert_spatial | 2 | 2.12 | 4.005252 | 0.39602→0.18549 | 0.39602→0.19795 | 3.609 | 0.012698 |
| pert_spatial | 3 | 3.10 | 8.034594 | 0.18549→0.09996 | 0.19795→0.12290 | 7.067 | 0.016577 |
| pert_tau | 2 | 2.16 | 4.036275 | 0.39846→0.17850 | 0.39846→0.19340 | 4.860 | 0.014816 |
| pert_tau | 3 | 3.18 | 8.071886 | 0.17850→0.09625 | 0.19340→0.12450 | 8.721 | 0.020958 |

"Novododana težina" je ∫(W_s−W_m)_+ B /∫W_s B, nije postotak čestica ni izravna energija. Na početku ista W, na kasnijem strong primary rekordu 8.72% prema toj opservabli, refinement 7.07%; base skoro nema migracijskog razlikovanja (0.28%). Samo P raste u oba receivera, B puno brže raste, pa relativno η pada. Viši selector η ne znači trajni lokalni recovery.

Potpisani normalizirani kanali za strong primary, η kao omjer iz §1:

| rekord | receiver | geometry | pressure dev | pressure iso | vis chain+rub | velocity projection | membership/residual | stvarni Δη | integral closure |
|--:|--|--:|--:|--:|--:|--:|--:|--:|--:|
| 2 | material | -0.237996 | 0.084644 | -0.052910 | 4.540e-5 | -0.013471 | 0.000898 | -0.218789 | 1.151e-6 |
| 2 | selector | -0.249534 | 0.080990 | -0.040667 | 4.658e-5 | -0.009497 | 0.014762 | -0.203899 | 1.319e-6 |
| 3 | material | -0.085272 | 0.167562 | -0.136902 | 8.118e-5 | -0.028269 | 0.000556 | -0.082232 | 1.235e-5 |
| 3 | selector | -0.125496 | 0.146302 | -0.091328 | 9.718e-5 | -0.019429 | 0.020953 | -0.068871 | 2.986e-5 |

Za strong primary, apsolutni repair P'−B'=−F' od dev pressure materijalni receiver u drugom rekordu +38.4397 (same-zone donor +30.0313, ostala tri +2.9279,+2.7698,+2.7107), a u trećem +344.5371 (+307.2980,+12.3523,+13.4786,+11.4082). Geometrija istodobno −490.8147 i −1761.7531 (stvara novi apsolutni manjak); iso pressure direktni repair točno 0, ali u relativnom omjeru negativni kanal. Za pomični selector apsolutni membership repair +37.0731 i +262.3281, što nije pressure niti local repair iste materije. Za veći grid zadnji analogni membership +219.3578, pozitivan ali ne prostorno identičan. Donorske brojke predstavljaju soft mask source attribution, ne dokaz da je svaka materialna granica razriješena.

### Neovisni Lagrangian receiver (immutable weights)

| pokus | rekord | t | η start→end, čestice | η Eulerian materijalni observer na istoj mreži/istom t | η selector | zatvaranje čestica |
|--|--:|--:|--:|--:|--:|--:|
| part_pert | 2 | 2.16 | 0.397270→0.177698 | 0.178480 | 0.193371 | -1.881e-4 |
| part_pert | 3 | 3.18 | 0.177698→0.095653 | 0.096249 | 0.124500 | -3.198e-4 |
| part_half | 2 | 2.15 | 0.397270→0.179150 | 0.179925 | 0.194658 | -1.870e-4 |
| part_half | 3 | 3.17 | 0.179150→0.096013 | 0.096622 | 0.124643 | -3.197e-4 |
| part_spatial | 2 | 2.12 | 0.396018→0.185460 | 0.185493 | 0.197948 | -5.334e-5 |
| part_spatial | 3 | 3.10 | 0.185460→0.099518 | 0.099963 | 0.122899 | -6.521e-5 |
| part_order5 | 2 | 2.16 | 0.397270→0.177740 | 0.178480 | 0.193371 | -7.859e-5 |
| part_order5 | 3 | 3.18 | 0.177740→0.095746 | 0.096249 | 0.124500 | -1.995e-4 |

Na strong primary zadnji hit, prava Lagrangian quadrature sa stalnim početnim W₀ daje η≈.09565 (order3) ili .09575 (order5), dok moving selector daje .12450. Veća mreža čestično .09952 vs selector .12290, tako razlika 2.34–2.88 postotnih bodova ostaje s istim predznakom. Čestična kvadratura ne tvrdi certified continuum; u coarse observeru mask residual max na zadnjem rekordu ~4.92, stoga je upravo čestična kontrola važna. U svim izmjerenim slučajevima oba omjera padaju. Pozitivni pressure i membership kanali NISU potpuni neto popravak, nego kompenzacije daleko većeg geometrijskog manjka.

Posebno, iz čestične kvadrature strong primary u trećem rekordu dev pressure relativni kanal +0.174993 razdvoji se na direktni apsolutni repair normiran B +0.252492 i učinak promjene kapaciteta −0.077499. Iso relative −0.144165 uz zero absolute repair. Na drugom je dev +0.085324 = +0.098834−0.013510, iso −0.053552. To je konkretna provjera (2)–(3) na istoj materiji.

Maksimalne relativne pogreške (svi Eulerian vremenski čvorovi, svi pokusi):

```json
{
  "poisson": 1.2062695544737324e-15,
  "soft_gap_negative": 0,
  "soft_bias": 0,
  "rho_trace": 2.886579864025407e-15,
  "direct_Pt": 0,
  "tracefree_pressure_receiver": 1.6906569076805743e-15,
  "pressure_gap": 1.7914635030688613e-15,
  "negative_soft_hessian": 0,
  "gradient_PDE": 2.640737686135255e-14,
  "PB_chain": 2.322284199016458e-14,
  "partition": 4.440892098500626e-16,
  "pressure_source_partition": 1.6863947098022189e-15,
  "pressure_dev_sum": 1.2348416497506236e-15,
  "weighted_PB_balance": 0.004179514633418355
}
```
Puni chain i Poisson/source-partition zatvoreni do roundoff reda 2e−14, tracefree receiver i pressure iso do 2e−15; ponderirani PB saldo na coarse zbog nelinearnog W i f, prostora i quadrature dostiže 0.00418 relativno, spatial refinement 0.00087. Integral η na Eulerian kontrolama do 5e−5 apsolutno; čestice cubic oko 3.2e−4, quintic oko 2e−4, spatial oko 6.6e−5. (Ne zamijeniti mali integralni closure s konvergencijom samog polja.) Velocity projection residual je odvojen i značajan u strong primary, npr. particle −0.02736 na zadnjem rekordu; na gušćoj mreži isti zadnji sampled record daje −0.01543 (ostaje nezanemarivo). Ovo je REFINE za kvantitativnu continuum reakciju i stvarne prirodne mikroskale, ne tvrdnja o certificiranim materialnim maskama ili globalnoj regularnosti.

**Zaključak:** u ovom stvarnom testu devijatorski tlak nije samo kočnica: direktno popravlja geometriju iste materije, dok izotropni dio mijenja relativni kapacitet, a nelinearna deformacija puno brže stvara novi manjak. Pomični selector prikriva dio pada regrutiranjem drugačije materije. To fizički razdvaja tri načina "obnove". Dokazana (6) daje potrebnu cijenu pressure repair ako je on održavan kroz rekorde. Ostaje glavni globalni zadatak: dokazati kumulativnu ogradu tog stvarnog tlačnog napora i geometrijske regeneratorne kompenzacije na prirodnim skalama, s punim signalom i svim povratima. Nije dokazana nemogućnost beskonačne regeneracije. ¾D₃ netaknuto.

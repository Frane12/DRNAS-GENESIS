# DRNAS — operacijski prag odziva i most prema rekordima
29.12.2026. Egzaktne bilance na glatkim prefiksima, racionalni periodički certifikat, uvjetni kriterij nastavka. Globalna regularnost OTVORENA.

## 1. Isti operator, dva pogleda: promjena konfiguracije i stvaranje gradijenata

Neka je Z=||∇u||₂² (puna enstrofijska normalizacija), L=−Δ, N(u)=−Π[(u·∇)u]. Za srednje-nulte perturbacije na T³ ili solenoidalne H¹ perturbacije na R³, definiramo
Q_u(h)=ν||∇h||₂²+⟨h,S(u)h⟩,
λ(u)=inf_{h≠0} Q_u(h)/||h||₂².

Za proizvoljne dvije pune glatke NS putanje s istom ν vrijedi H'=−Q_u(v−u), H=||v−u||²/2. Uzmimo sada v(x,t)=u(x+r e_i,t), egzaktno rješenje istog operatora. Za svaki r≠0 vrijedi, bez neovisnosti donora ili umjetnog ponovnog starta,

||δ_{r e_i}u(t)||²≤||δ_{r e_i}u(0)||² exp(−2∫₀ᵗλ(u(s))ds).

Zbrojimo i podijelimo s r², zatim u glatkom prefiksu propustimo r→0. Dobivamo

**Z(t)≤Z(0) exp(−2∫₀ᵗλ(u(s))ds).**

To je stvarni fluid, ne zamišljena razlika: prostorni pomak cijele putanje dopušten je simetrijom operatora. Jednako se identitet dobiva diferenciranjem pune NS po koordinatama. Za Z>0 definiramo nenegativnu spektralnu razliku (gap)

d(u)=Z⁻¹ Σ_i [Q_u(∂ᵢu)−λ(u)||∂ᵢu||²]≥0.

Tada egzaktno
Z'=−2Σ_i Q_u(∂ᵢu),    (log Z)'=−2[λ(u)+d(u)].

U(d) je samo razlika između stvarne prostorne deformacije i najnepovoljnijeg dopuštenog smjera. Ne dodaje se kao nova nezavisna disipacija. Na rekordima Z(t_J)=2^J Z(0) slijedi

∫₀ᵗⱼ [−λ(u)−d(u)]ds=J log(2)/2,
∫₀ᵗⱼ λ_−(u) ds≥J log(2)/2.

Ovdje λ_−=max(−λ,0). Konačna ∫₀ᵀ λ_− dt osigurava uniformno Z na glatkom prefiksu do T, pa standardni H¹ kriterij nastavka za ν>0 isključuje prvu singularnost u T. U R³ energija već kontrolira L²; na T³ nulti srednji tok osigurava Poincaré (ili se konstantni srednji tok izdvoji Galilejevom transformacijom). Ovo je dovoljan uvjet, nije dokazan za svako početno polje.

Nezavisna gruba procjena koristi ||h||₄²≤C||h||₂^(1/2)||∇h||₂^(3/2), pa |⟨h,S(u)h⟩|≤C√Z||h||₂^(1/2)||∇h||₂^(3/2). Young daje λ_−≤Cν⁻³Z². Energetska bilanca kontrolira ∫Z, ne ∫Z². Dakle taj korak ne zatvara globalnu regularnost. Potrebna je nova zajednička kontrola stvarnog smjera d(u) i negativnog spektralnog ruba kroz istu punu povijest. Nema trošenja ¾D₃.

## 2. Egzaktni prag svih perturbacija sinusnog smicanja

Na 2π-periodičkom T³ s nultim srednjim tokom, referenca u=Ae^(−νt)sin y e_x. Označimo S₁=S(sin y e_x), a=Ae^(−νt)/ν≥0. Na mean-zero solenoidalnom prostoru je L pozitivno invertibilan. Za g=L^(1/2)h,

Q_u(h)=ν⟨g,(I+aC)g⟩,    C=L^(−1/2) Π S₁ Π L^(−1/2).

C je kompaktan samoadjungiran operator; translacija y→y+π konjugira ga u −C. Zato je spektralni rub simetričan i μ=||C||. Točan prag (nije numerička prilagodba) glasi

**a_* = 1/μ,   Q_u≥0 ⇔ a≤a_*.**

Ispod praga sve dopuštene promjene imaju H'≤0 prema ovoj referenci, neovisno o amplitudi promjene. Iznad praga postoji solenoidalna glatka promjena s H'>0, no nisu sve promjene rastuće. Ako početno A/ν>a_*, referentni operator prelazi u klasu univerzalne kontrakcije u t_c=ν⁻¹ log(A/(νa_*)); poslije t_c razlika svake usporedne glatke putanje prema referenci ne raste. Ne tvrdimo stvarni obrat svake putanje upravo u t_c.

### Razdvajanje svih Fourierovih blokova

S₁=(cos y/2)J, gdje J razmjenjuje x- i y-komponentu, a z-komponentu šalje u nulu. Fiksiraj horizontalni k_h=(k_x,k_z), diskretni y-broj n, q_n=|k_h|²+n². C spaja samo n i n±1, s blokom P_n J P_{n+1}/(4√(q_n q_{n+1})), P=solenoidalna projekcija. Nema sprezanja između različitih k_h.

* k_h=0: srednje-nulti solenoidalni modovi imaju n≠0 i y-komponentu nula; C=0.
* |k_h|²≥2: ||C||≤||S₁||∞/|k_h|²=1/(2|k_h|²)≤1/4.
* k_x=±1,k_z=0: solenoidalna baza e_n=(-n,k_x,0)/√(1+n²) i e_z. Aktivna skalarna traka ima susjedni modul |2n+1|/[4(1+n²)(1+(n+1)²)]. Svaka veza ≤1/8 (za n≥0, 2(2n+1)≤(1+n²)(1+(n+1)²), a negativni n refleksija); redni zbroj ≤1/4. e_z je u jezgri.
* k_x=0,k_z=±1: baza x i e_n=(0,1,−n/k_z)/√(1+n²). Nastaju dvije odvojene skalarne trake, jedna s e na parnim n i x na neparnim, druga obrnuto. Susjedna veza je 1/[4q_n√q_{n+1}] za e_n→x_{n+1}, odnosno 1/[4√q_n q_{n+1}] za x_n→e_{n+1}, q_n=1+n². Svi elementi mogu biti realni nenegativni u toj bazi. Predznak k_z ne mijenja normu. Realni svjedoci dobivaju se conjugiranim suprotnim k_h.

### Racionalni certifikat kroz beskonačni rep

Režemo samo ove dvije posljednje trake na |n|≤N, N=128. Ostali k_h već su analitički pokriveni. Za odrezani C_N vrijedi ||C−C_N||≤1/(2(1+N²)^(3/2))<1/(2N³), jer su svi izostavljeni susjedni elementi na |n|≥N na oba kraja i svaki red ima najviše dvije takve veze. Ovo je operatorska ograda, ne DNS aproksimacija.

Za tridiagonalni C_N pozitivnost m I−C_N provjerava se egzaktnim Schurovim pivotima d_{−N}=m, d_{n+1}=m−a_n²/d_n. Kvadrati veza a_n² su racionalni (16q_n²q_{n+1} ili 16q_n q_{n+1}² u nazivniku). Pozitivni svi pivoti znače pozitivno definitnu matricu. Prvi strogo negativan pivot nakon pozitivnih dokazuje negativnu kvadratnu formu. Zbog bipartitnog spektra gornji rub je norma.

Zasebna egzaktna provjera (audit_shear_threshold.py, Python Fraction):
- e na parnim n, m=25249737138/10¹¹: prvi negativni pivot na n=4;
- e na parnim n, m=25249737139/10¹¹: svi pivoti pozitivni;
- e na neparnim n, m=19/100: svi pivoti pozitivni.

Stoga
0.25249737138 < μ < 0.25249737139+1/(2·128³).
Eksplicitno provjereni racionalni recipročni interval daje

**3.9604335 < a_* < 3.9604373.**

Ovo oštro zamjenjuje prijašnji dovoljan prag A≤2ν i svjedok A>4ν, za navedeni sinusni periodički profil. Nije prag svih generalnih 3D fluidnih režima. Kontinuumske R³ i periodičke klase ostaju odvojene.

## 3. Što se dalje povezuje

Isti Q_u definira odziv svake perturbacije, klasu mogućih snaga rasta i stvarni Z' iz translacijskih smjerova. Sljedeća meta je zajednička evolucija λ i spektralne razlike d(u), puna nelinearnost i tlačni odgovor, uz sve međurekordne padove; ne pretpostaviti da je d dovoljno velik niti da λ mora preokrenuti. 

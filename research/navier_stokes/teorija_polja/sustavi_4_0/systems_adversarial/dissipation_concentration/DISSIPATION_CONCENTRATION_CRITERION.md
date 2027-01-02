# FIZIKA FIRST: troosna koncentracija stvarne disipacije

Analitički nastavak maina 73f6929ccb0f1cadf1cacb1d196a17380830a828.
**PASS: kriterij nastavka i potpisani zakon brzine. OPEN: univerzalna a priori ograda. ¾D₃ netaknuto.**
Ovo je formulacija poznatog kritičnog kriterija gradijenta/strain tenzora u
energetskom satu, s egzaktno potpisanim lokalnim i troosnim računom;
nije tvrdnja novog globalnog dokaza niti novosti standardnog kriterija.
Ovdje nema numeričke verifikacije kasnog rasta.

## 1. Stvarni rad i gustoća

Puna neforsirana nestlačiva NS na R³, ν>0, glatko solenoidno početno polje
s konačnom energijom i dovoljnom Soboljevljevom regularnošću. Sve račune
izvodimo na glatkim konačnim prefiksima, uz integrabilnost za parcijalnu
integraciju; zatim lokalni nastavak u H¹. Nulto polje je trivijalno.

A_ij=∂_j u_i, S=(A+Aᵀ)/2, Ω=(A−Aᵀ)/2, H=∇²p, ω=curl u,
E=||u||₂²/2, Z=||ω||₂²/2=||S||₂².
Definiraj pravi lokalni gubitak (viskozna pretvorba mehaničkog rada u toplinu)
d=2ν|S|², tenzor D=2ν SᵀS=2ν S², M=∫d=2νZ.

Za jedinični smjer n vrijedi d_n=nᵀDn=2ν|Sn|².
Trace D=d, pa zbroj u bilo kojem ortonormiranom okviru daje jedno te isto d.
Ne zbrajati sve kose smjerove kao zasebne potrošnje. D ne nosi znak
vlastitih vrijednosti S, stoga S ostaje dio stanja.
Lokalna fizička energija e=|u|²/2 zadovoljava:
∂ₜe+div[(e+p)u−2νSu]=−d.
Globalno E′=−M. Alternativni Laplaceov saldo ima gustoću ν|A|²
i drugi površinski tok; globalne gustoće integriraju se jednako, ali
lokalno nisu iste. Ovdje koristimo 2ν|S|², ne oba računa.

ρ=d/M, ∫ρ=1. C=||ρ||_{3/2}=(∫ρ^{3/2})^{2/3}, ℓ_eff=C^{-1}.
Ako je ρ uniformno raspoređeno u volumenu V, C=V^{-1/3}.
Energetski sat dμ=M dt=−dE.
Jedna koncentracijska akcija:
  A_c(t)=∫₀ᵗ C dμ=∫₀ᵗ ||d||_{3/2} dt
       =2ν∫₀ᵗ ||S||₃² dt.
Ne radi se o još jednoj energiji. Dimenzija A_c je ν²; A_c/ν² invarijantna
je na u_λ(x,t)=λu(λx,λ²t) (ν fiksan). E_λ=λ^{-1}E, C_λ=λC.

## 2. PASS: ako i samo ako na konačnom vremenu

Neka G označava univerzalnu interpolacijsku konstantu u
||ω||₃²≤G||ω||₂||∇ω||₂, iz Höldera i Soboljeva ulaganja.
Z′=∫ωᵀSω−ν||∇ω||₂².
Hölder i kvadrat daju uz b=||∇ω||₂:
Z′≤G||S||₃√(2Z)b−νb²≤G²||S||₃² Z/(2ν)
   =G²||d||_{3/2} Z/(4ν²).
Dakle
  log(Z(t)/Z(0)) ≤ (G²/(4ν²)) A_c(t).
Ako je A_c(T)<∞, H¹ norma uniformno je ograničena, a standardna lokalna
H¹ teorija (vrijeme lokalnog nastavka ovisi o H¹ normi i ν) nastavlja
rješenje na i preko T<∞. Obratno, za glatki nastavak kroz T
uz početnu dovoljnu Soboljevljevu regularnost ||S||₃² je ograničeno
na kompaktnom vremenskom intervalu i A_c(T)<∞.

Na prvim dosezima R_j=2^j Z(0), t_j:
  ∫_{t_j}^{t_{j+1}} C dμ ≥ (4ν²/G²) log 2.
Stoga hipotetska singularna evolucija mora kumulativno potrošiti
A_c(t_J)≥(4ν²/G²)J log 2. Ovdje se log 2 koristi samo jednom.
Budući da Δμ_j=E(t_j)−E(t_{j+1})>0 i ΣΔμ_j≤E(0),
sup_{[t_j,t_{j+1}]} C ≥ (4ν²/G²)log 2 / Δμ_j →∞.
To je nužna rastuća koncentracija po jedinici stvarno disipirane energije.
Ne zahtijeva monotoni rast C, ne zabranjuje JOJO, migraciju ili ponovno
širenje. Ne implicira da se prostorni maksimum nalazi na istoj čestici.

## 3. PASS: oštrija potpisana troosna grana (Miller)

λ₁≤λ₂≤λ₃ su eigenvalues S, suma 0. Zadrži znak deformacije.
Za glatko polje vrijedi ∫tr(A³)=0: za traceless A tr(A³)=3det A,
a det∇u je divergencija po Piolinoj identiteti, uz nestajuće rubne tokove.
Ekspanzija tr(A³)=tr(S³)+3tr(SΩ²) daje Betchovljev identitet.
Iz materijalne jednadžbe S i ∫S:H=0 slijedi
Z′=−2ν||∇S||₂²−(4/3)∫tr(S³)
  =−2ν||∇S||₂²−4∫det S.
To je točna globalna jednakost, ne dodatna jednadžba energije.
Pointwise −4det S≤2(λ₂)_+ |S|²: kad λ₂≤0, lijevi član ≤0;
inače 2|λ₁λ₃|≤λ₁²+λ₃².
Uz ||S||₃²≤G_s||S||₂||∇S||₂,
 Z′≤2G_s||(λ₂)_+||₃ √Z ||∇S||₂−2ν||∇S||₂²
   ≤ G_s²||(λ₂)_+||₃² Z/(2ν).
Postavi d₂=2ν(λ₂)_+², C₂=||d₂||_{3/2}/M.
0≤d₂≤d; C₂≤C, to je podudio, ne drugi račun disipacije.
  log(Z(t)/Z(0)) ≤ (G_s²/(4ν²))∫₀ᵗ C₂ dμ.
Isto na svakom udvostručenju. Dakle singularni niz mora imati divergentnu
koncentraciju upravo u potpisanoj konfiguraciji s dvama pozitivnim
strain smjerovima. Sam intenzitet viskoznosti bez znakova nije dovoljan
za razlikovanje konfiguracija. Ne tvrdi se da su eigenvectori neovisni.
Degeneracije: λ₂ je Lipschitz kao funkcija simetrične matrice; kriterij ne
dijeli spektralnim razmakom. Pozitivni dio čuva je bez umjetnog odabira osi.
Standardni izvor: Evan Miller, A regularity criterion for the Navier-Stokes
equation involving only the middle eigenvalue of the strain tensor,
https://arxiv.org/abs/1710.05569 . Ovdje je izvod samostalan.

## 4. PASS: stvarna brzina koncentracije, sva polja simultano

D_t=∂ₜ+u·∇. Iz gradijenta pune NS:
(D_t−νΔ)S=B, B=−S²−Ω²−H,
−Δp=|S|²−|ω|²/2.
Zato egzaktno, bez fiksiranja pressure sign:
 (D_t−νΔ)D=R=2ν(BS+SB)−4ν²Σ_k (∂_k S)².
 (D_t−νΔ)d=g=tr R
  =−4ν tr(S³+SΩ²+SH)−4ν²|∇S|².
Na materijalnim zonama Reynolds daje ∫_R D:
 d/dt ∫_R D=ν∫_{∂R} ∂_n D+∫_R R.
Boundary flux se na paru susjednih materijalnih zona poništava.
Eulerian zone zahtijevaju dodatni transport; nema resetiranja povijesti.
Ovdje H ulazi lokalno, iako se njegova prostorna integracija u trace
balansu g poništava. Nikakva pretpostavka lokalnog pressure braking.

I=∫d^{3/2}>0, C=I^{2/3}/M. Puna egzaktna skalarna brzina:
 C′/C = [∫√d g − (ν/2)∫d^{-1/2}|∇d|²]/I − M′/M.
M′=∫g. Čisti difuzijski član koncentracije ≤0; ostali potpisani članovi
nisu pojedinačno monotoni. Pri nuli d koristimo kontinuiranu/regulariziranu
interpretaciju: |∇d|²/√d≤8ν√d |∇S|². Sve polje, svi lokalni povrati.

Troosna koncentracijska matrica:
 J=∫√d D, K=J/(M I^{1/3}), tr K=C, K⪰0.
Fiksni kosi n: C_n=nᵀKn. Zbroj tri ortogonalna C_n=C.
Za trenutni K′ vrijedi
 J′=∫[√d R + Dg/(2√d) + νD|∇d|²/(4d^{3/2})
                  −νΣ_k (∂_k d)(∂_k D)/√d],
 K′=J′/(M I^{1/3})−(M′/M+I′/(3I)) K.
Izvod je Leibnizov zakon za D_t−νΔ i globalni transport se poništava.
Križni gradijenti ostaju; trace vraća prethodnu C′ jednakost.
Na d=0 interpretacija po regularizaciji, D=O(d), ∇D=O(√d |∇S|);
singularni zapisi su integrabilni i nestaju tamo gdje S=0.
Ako se n okreće, (nᵀKn)′=nᵀK′n+2n′ᵀKn.
Pri sudaru eigenvalues koristi cijeli spektralni projektor ili varijaciju
simetrične matrice, ne lažnu pojedinačnu eigenvector rotaciju.
Moguće je proširiti isti račun na sve materijalne zone, uz jedan zajednički
normalizator i njihov konzervativni boundary flux.

## 5. PASS: formulacija kriterija preko brzine

Za T<∞, E_* = lim_{t↑T} E(t), postoji iz energetskog salda.
Na glatkom prefiksu C je lokalno apsolutno kontinuirano.
C(t)≤C(0)+∫₀ᵗ(C′)_+ ds. Tonelli daje
 A_c(T) ≤ C(0)(E(0)−E_*) +
                  ∫₀ᵀ (E(s)−E_*) (C′(s))_+ ds.
Konačnost desnog integrala dovoljna je za regularnost; svaka hipotetska
singularnost mora imati divergentnu energijski ponderiranu pozitivnu
brzinu koncentracije. Za glatki nastavak kroz T integral je konačan
uz smooth H^s podatke; C i C′ ostaju ograničeni. Za netrivijalno glatko
polje na kompaktnom intervalu M ostaje pozitivno: F=Z/E ispunjava
F′≤2||S||∞ F preko ||∇ω||₂² E≥2 Z², a E′=−2νFE,
pa E ne može postati nula na tom glatkom intervalu. Z>0 jer je u u L².
Ne treba unaprijed znati E_* u praktičnom DOVOLJNOM kriteriju:
može se koristiti veći sadašnji E(s)≥E(s)−E_*.
Nužni integral brzine nije dodatni zahtjev uz A_c niti dvostruki log 2.
Precizan zadatak je kontrolirati (C′)_+ potpisanim punim R i g računom.

## 6. NEMESIS analitički kontratest i granica zaključka

Trenutna C nije ograničiva samo početnim E i Z:
uzmi kompaktno glatko solenoidno u_h(x)=λ^{1/2}U(λx).
Z_h je fiksan pozitivni udio Z(0), E_h=λ^{-2}E_U, d_h se reskalira
kao λ³d_U(λx), pa ||d_h||_{3/2}=λ||d_U||_{3/2}.
Dodaj drugi udaljeni kompaktni solenoidni uzorak s disjunktnim osloncem,
amplitudu i širinu podesi da ima E_b=E(0)−E_h>0 i Z_b=Z(0)−Z_h>0.
E, Z i M su točno fiksni, a C≥λ||d_U||_{3/2}/M→∞.
To su dopuštena početna polja pune NS, ne konstruirani singularni tokovi.
FAIL: svaka uniformna trenutna ograda C≤f(E,Z,ν).
OPEN: uniformna dinamička integralna ograda kroz istu evoluciju,
osobito koncentracijski signed λ₂+ podudio, i eventualna veza s
73f6929 normaliziranom akcijom. Ni sama konačna energija, ni trenutni
smjer, ni pojava velikog C ne dokazuju blowup. Nema trošenja ¾D₃.

Sljedeći numerički test: na originalnim K5 opt09 64/96/128/144 i dt/2
iz istih punih stanja mjeriti d, d₂, C, C₂, K i K′, pojedinačne g
članove te periodičke, prostorne i vremenske reziduale. Prije zaključka
kontrolirati dealiased H, fizički RHS vs Galerkin projekciju, ∫C dμ
i svaki blok. Nije izvršeno u ovom analitičkom koraku.

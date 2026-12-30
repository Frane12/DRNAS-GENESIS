# Lokalni kritični trošak stvarnog rekorda i egzaktni rubni energetski prijenos

30.12.2026. Nastavak WIDE_AUDIT_LOCAL_CAUSAL_BRIDGE na mainu 1c7417c6812df7bd78bb08700159a434d58343ef. **GLOBAL REGULARITY — OPEN.** Dokaz na proizvoljnom kompaktnom glatkom prefiksu, bez pretpostavljanja buduće regularnosti, tipa I, monotone geometrije ili novih rezervi. Interni analitički izvod; neovisni audit konstanti i pretpostavki obvezan. Ne tvrdimo bibliografsku novost.

## 1. Stvarni rekord i pokretna zona

Neka u bude glatko solenoidalno neforsirano 3DNS rješenje na R³, ν>0, konačne kinetičke energije, dovoljnih ograničenih derivacija na svakom kompaktnom glatkom prefiksu. ω=curl u, S=sym ∇u, w=|ω|, U=||u||₂², Z=||∇u||₂². U fiksnom presjeku t neka w(t,x)=M>0, uz ||ω(s)||∞≤M na cijelom prozoru koji slijedi (npr. stvarni prvi rekord). Neka

    R=sqrt(ν/M),   h=ε/M,   0<ε<1,   h≤t.
    c(0)=x,
    c'(r)=−avg_{B_R(c(r))} u(t−r,z) dz,  r∈[0,h].

Ovo nije nametnuta idealna putanja niti putanja pojedinačne materijalne čestice: to je točno određena koherentna pokretna zona iz srednje brzine istoga polja. Prosječno polje je solenoidalno i glatko; centri postoje na glatkom prefiksu. Konačna energija dodatno ograničava brzinu tog centra za svaki fiksni R.

Definirati dvije dijagnostike iste lokalne povijesti:

    G(r)=∫_{B_R(c(r))}|∇u(t−r,z)|² dz,
    Gω(r)=∫_{B_R(c(r))}|ω(t−r,z)|² dz,
    D=(νR)^−1 ∫_0^h G(r)dr,
    Dω=(νR)^−1 ∫_0^h Gω(r)dr ≤ 2D.

Obje su bezdimenzijske i invarijantne pod prirodnim NS skaliranjem uλ(x,t)=λu(λx,λ²t). Lokalno nije općenito Gω=G (mogući rubni članovi), stoga koristimo točnu pointwise ogradu |curl u|²≤2|∇u|².

**Tvrdnja.** Postoje univerzalni ε>0 i δ>0 takvi da svaki opisani stvarni maksimum zahtijeva D≥δ. Ne tražimo prostorno fiksnu kuglu, pretpostavljenu koncentraciju, zadani oblik vrtnje ni apriornu ogradu tlaka.

## 2. Kontrola izlaza difuzijske povijesti

Krenuti od x unatrag po stvarnom driftu:
    dX_r=−u(t−r,X_r)dr+sqrt(2ν)dB_r.
Zaustaviti pri τ=inf{r:|X_r−c(r)|≥R/2}, uz τ=∞ ako nema izlaza do h. Ključna relativna jednadžba:
    d(X_r−c(r))=−[u(t−r,X_r)−avg_{B_R(c(r))}u(t−r)]dr+sqrt(2ν)dB_r.

Za ne-zaustavljeni prijelaz iz točke x, gustoća p_r ima masu 1 i ||p_r||∞≤C_H(νr)^−3/2. To slijedi iz Nashove nejednakosti i solenoidalnosti vremenskog drifta: L¹ kontrakcija, L² identitet, zatim dualno L²→L∞ i kompozicija u sredini. Isti se gornji bound može koristiti za nenegativne funkcije na preživjelim putanjama (zaustavljanjem se masa samo uklanja). Ne traži se Gaussov rep s centrom u početnoj x. U R³ je prethodni konzervativni C_H=.166877976840616; za dokaz ovdje može se uzeti bilo koja valjana veća univerzalna konstanta. Srodna teorija: [Seregin–Silvestre–Šverák–Zlatoš, On divergence-free drifts](https://mathweb.ucsd.edu/~zlatos/Papers/div-free-drifts_7.pdf).

Interpolacija mase i L∞ gustoće daje za p≥1:
    E[1_{r<τ}|f(X_r)|]≤C_H^(1/p)(νr)^−3/(2p) ||f||_p
za f podržanu unutar B_R(c(r)). Vrijedi i ako se f mijenja s r.

Poincaré–Sobolev na kugli u R³:
    ||u−avg_B u||_{L6(B_R)} ≤ C_PS ||∇u||_{L2(B_R)}.
Konstantu ne treba prenositi s periodične normalizacije. Stoga očekivana apsolutna relativna konvektivna udaljenost do τ∧h iznosi najviše

    C_H^(1/6) C_PS ν^−1/4 ∫_0^h r^−1/4 sqrt(G(r))dr
      ≤ sqrt(2) C_H^(1/6) C_PS ν^−1/4 h^1/4 (∫G)^1/2
      = C_d R ε^1/4 sqrt(D).

Doob L² za 3D Brownovo gibanje daje E sup_{r≤h}|sqrt(2ν)B_r| ≤ 2 sqrt(6νh). Ako τ≤h, relativna udaljenost do prvog izlaza je najmanje R/2. Markovova nejednakost zato daje

    P(τ≤h) ≤ 4sqrt(6) sqrt(ε)+2 C_d ε^1/4 sqrt(D).

Ne proglasiti izlaz nemogućim; točan izlazni doprinos ostaje u sljedećoj bilanci. Ova kontrola ne ograničava brzinu translacije centra c.

## 3. Puni izvor vrtložnosti: lokalni dio i harmonijski ostatak

Na svakom ranijem presjeku odaberemo glatki χ s 0≤χ≤1, χ=1 na B_{3R/4}(c), podržan u B_R(c). Definiramo iz ISTOG polja, ne iz nezavisnog kandidata,
    u_N=curl (−Δ)^−1(χω),    u_H=u−u_N.
Po ∆u=−curl ω, u_H je harmonijska na B_{3R/4}(c). Ne pretpostavlja se u_H=0 ili mali udaljeni tlak; ukupni u ostaje isti stvarni NS drift. Lokalni Biot–Savart izvod koristi poništenje div u, ne pretpostavku da je χω solenoidalno. Fourier/Riesz daje ||∇u_N||₂≤||χω||₂ i ||∇u_N||₄≤C_CZ||χω||₄, standardna L⁴ ograničenost operatora nultog reda. Srodna lokalizacija: [Tao, Localization and compactness properties of the Navier–Stokes global regularity problem](https://arxiv.org/abs/1108.1165).

Budući da |ω|≤M na istom prozoru,
    ||∇u_N||₄≤C_CZ M^1/2 Gω(r)^1/4.
Harmonijski mean-value estimate za ∇u_H na unutarnjoj kugli daje
    sup_{B_{R/2}}|∇u_H|≤C_h R^−3/2(sqrt(G(r))+sqrt(Gω(r))).
(Svaka točka jezgre ima kuglu radijusa R/4 unutar harmonijskog područja; dovoljno je uzeti C_h=(|B_1|/64)^−1/2.)

Zbroj, s istom zaustavljenom putanjom, bez dvostrukog računanja:
    E∫_0^{τ∧h}|S(t−r,X_r)| dr
      ≤ C_n ε^3/8 Dω^1/4 + C_h sqrt(ε)(sqrt(D)+sqrt(Dω)),
gdje C_n=2^(3/4) C_H^(1/4) C_CZ. Izračun prvog člana:
    ∫_0^h (νr)^−3/8 M^1/2 Gω(r)^1/4 dr
      ≤ 2^(3/4) ν^−3/8 M^1/2 h^3/8 (∫Gω)^1/4.
Hölder 4 i 4/3 koristi ∫_0^h r^−1/2 dr=2sqrt(h); skaliranjem R,h dobiva se točno ε^3/8 Dω^1/4. Harmonijski dio Cauchy–Schwarz u vremenu daje R^−3/2 sqrt(h) sqrt(νR) =sqrt(ε). Znak q nigdje nije nametnut.

## 4. Egzaktno trostruko podrijetlo vrha, te univerzalna donja cijena

Bez dijeljenja s w, čak i uz proizvoljne nule, puna vrtložna dinamika glasi
    (∂t+u·∇−νΔ)w²=2ω·Sω−2ν|∇ω|².
Za bilo koji r0∈[h/2,h] uz σ=τ∧r0, Itô na glatkom prefiksu daje točno
    M²=E w²(t−σ,Xσ)+2E∫_0^σ [ω·Sω−ν|∇ω|²](t−r,X_r)dr.
Dakle na stvarnom vrhu imamo tri zajednička doprinosa:
    izlazni (rubna predaja) + unutarnji stariji predak + neto lokalni potpisani rad = M².
Za svaki r0 članovi koriste isti u, isti σ i stvarni izlazni presjek. Viskozna disipacija u ovom identitetu ostaje potpisana; u G se ne dodaje kao neovisni budžet. U prosjeku r0 ravnomjerno na [h/2,h] (vanjski matematički prosjek, ne nova dinamika):
* izlazni doprinos podijeljen s M² ≤ P(τ≤h);
* unutarnje starije podrijetlo ≤ (2/h) C_H (νh/2)^−3/2 ∫Gω /M² = C_a ε^−5/2 Dω, C_a=2^(5/2)C_H;
* lokalni potpisani rad podijeljen s M² ≤ 2 E∫|S|, gdje smo samo za tu gornju procjenu odbacili negativnu −ν|∇ω|².

Dobiva se nužna zajednička nejednakost
    1 ≤ 4√6√ε + 2 C_d ε^1/4 D^1/2
         + C_a ε^−5/2 Dω + 2 C_n ε^3/8 Dω^1/4
         + 2 C_h √ε (D^1/2+Dω^1/2).

Odabir ε=2^−14 daje 4√6√ε<1/8; Dω≤2D. Za D≤1 sva preostala potenciranja D mogu se odozgo ograditi s D^1/4. Neka
    K=2 C_d ε^1/4 + 2 C_a ε^−5/2 + 2^(5/4) C_n ε^3/8
       + 2 C_h√ε(1+sqrt(2)).
Tada D≤δ=min(1,(1/(2K))^4) daje desnu stranu <1/8+1/2, kontradikcija. Stoga D>δ>0, neovisno o M, ν i početnom polju. Konstantu izvodimo u smislu valjanih standardnih operatornih konstanti; ne navodimo lažnu numeričku optimalnost. Opća regularnost ne slijedi: ovo je strogo nužna lokalna kritična cijena, usporediva s ciljem lokalne ε-regularnosti, ne globalna kontrola.

Ako w(t,x)≥ηM, 0<η≤1, ista formula vrijedi s η² na lijevoj strani (odabrati manji ε prema η). Na svim dovoljno kasnim prvim rekordima hipotetskog singularnog fluida prozor h stane unutar izvornog t=0 prefiksa, jer su M_j→∞ i t_j ograničeni odozdo pozitivnim regularnim vremenom. Ako maksimum nije dosegnut, uzeti η<1 i stvarne skoro-maksimalne točke.

Kontekst poznatih lokaliziranih rezultata, ne zamjena za njih: [Barker–Prange, localized smoothing and concentration of critical norms](https://arxiv.org/abs/1812.09115); [Barker–Prange, quantitative regularity via spatial concentration](https://link.springer.com/article/10.1007/s00220-021-04122-x).

## 5. Puni tlak i energetski rub točno iste zone

Prepisati centar unaprijed: y(s)=c(t−s), y'(s)=avg_{B_R(y(s))}u(s), s∈[t−h,t]. U fiksnim koordinatama z∈B_R(0) staviti v(s,z)=u(s,y(s)+z)−y'(s), p_y=p(s,y(s)+z). Onda div v=0, ∫_{B_R}v=0 i puna jednadžba ostaje
    v_s+v·∇v=−∇p_y+νΔv−y''(s).
Množenjem s v i integriranjem, inertni član −y''·∫v nestaje egzaktno jer je centar izabran iz srednje brzine. Za lokalnu relativnu pohranu K_R=1/2∫_{B_R}|v|² vrijedi

    K_R'(s)+ν∫_{B_R}|∇v|²
      = Φ_R(s),
    Φ_R= −∫_{∂B_R}( |v|²/2 + p_y ) v·n dS
          +ν∫_{∂B_R} v·∂_n v dS.

Neto Φ_R zadržava transport, puni ne-lokalni kazneni/tlačni rad i viskozni rub. Konstantni gauge tlaka ne doprinosi jer ∫∂B v·n=0. Nije dopušteno zamijeniti puni Φ njegovim pozitivnim dijelom i zaključiti da je to vlastiti izvor.

Na stvarnom maksimumu iz 4 nužno
    [K_R(t−h)−K_R(t)+∫_{t−h}^t Φ_R(s)ds]/(ν²R) = D > δ.
Tako je nužna lokalna kritična cijena direktno povezana s stvarnim lokalnim energetskim rubom. Ovo je druga perspektiva ISTE energije; nikakva dodatna rezerva. Fizičko pitanje je ima li istoga fluida dovoljno relativne pohrane ili mora dobiti točan potpisani unos kroz rub. Na svakoj novoj skali bilanca vrijedi ponovno, ali pri preklapanju se ne smije isti unos zbrojiti više puta.

**Kontrola bez singularnosti:** na egzaktnom periodičkom posmičnom rješenju u=A0 exp(−νs) sin(y) e1 (torus 2π), mala kugla R bez omatanja u razvedenoj koordinati, središnji y,z ne mijenjaju se. v=A(s)(sin(y)−avg_B sin(y))e1. Nelinearni i tlačni rub su nula simetrijom x, te K_R'=−2νK_R. Viskozni rub ν∫∂ v·∂nv=ν∫_B(|∇u|²−|v|²) daje egzaktno gornju bilancu. Viskozni rub može biti nenult, premda globalna kinetička energija opada. To je analitička periodička kontrola, ne R³ DNS i ne tvrdnja da su sve kugle materijalne.

## 6. Može li stvarni centar promijeniti skalu bez lokalne cijene?

Na istom presjeku usporediti dva centra određena istim poljem, jednakog smjera vremena, velikog R i malog r=R/2. Označimo ih c_R(s), c_r(s). Početni razmak ≤R/4. Dok je |c_r−c_R|≤R/2, B_r(c_r)⊂B_R(c_R). Zato Poincaré na velikoj kugli daje

    |c'_r−c'_R| = |avg_{B_r(c_r)}u−avg_{B_R(c_R)}u|
       ≤ |B_r|^−1/2 ||u−avg_{B_R}u||_{L2(B_R)}
       ≤ C_P R^−1/2 ||∇u||_{L2(B_R)}.

C_P je fiksna univerzalna konstanta (s faktorom volumena za r=R/2). Cauchy na zajedničkom intervalu duljine h:
    sup |(c_r−c_R)(s)−(c_r−c_R)(s0)| ≤ C_P R^−1/2 sqrt(h) (∫G_R)^1/2.
Ovo vrijedi do prvog izlaza iz razmaka R/2. Ako se dva prvobitno bliska centra odvoje do tog razmaka prije kraja prozora, nužno
    ∫G_R ≥ R³/(16 C_P² h),
    D_R ≥ R²/(16 C_P² νh)=1/(16 C_P² ε)  ako h=εR²/ν.
Dakle promjena srednje transportne putanje među bliskim skalama ima eksplicitnu lokalnu kritičnu cijenu. Ako D_R ispod tog praga, kugla male skale ostaje unutar velike, dopuštajući egzaktno knjiženje naslijeđene pohrane. Ne tvrdi se da su različiti kasniji globalni rekordi unaprijed blizu niti da se svi moraju nastaviti iz istog centra.

Za dvije ugniježđene kugle (ili bilo koji mjerljivi podskup A⊂B pozitivnog volumena) točan prostorni rastav:
    K_B=K_A+(|A|/2)|avg_A u−avg_B u|²
          +(1/2)∫_{B\A}|u−avg_B u|².
Na preklapajućim kuglama prvo razdvojiti presjek i dva disjunktna ostatka; isti dio ne smije dvaput postati novi donor. Ovo je egzaktno fizičko knjigovodstvo promjene zone, ali dijeljenje različitim radijusima ostavlja kritičnu cijenu potencijalno neograničenom.

Još jedna kontrola multiplicitetâ bez pretpostavke o položaju maksimuma: za fiksni R prosječni centarski drift div=0, pa preslikavanje x→c(r;x) čuva volumen. Tonelli daje
    ∫_{R³} D_R(t,x) dx = |B_R|/(νR) ∫_{t−h}^t Z(s)ds.
Stoga skup svih η-visokih točaka F_η ima mjeru ≤ |B_R|/(δ_η νR)∫ Z, pri ε,δ biranim za η. Ovo zadržava preklapanje svih zona jednom kroz volumen centara, ne rješava točkaste maksimumove.

## 7. Točno što ostaje i kako testirati

* **DOKAZANO na glatkom prefiksu:** svaki stvarni dovoljno kasni vrh zahtijeva D>δ; dobiven zajednički lokalni tlak/energija-rub identitet, te cijena odvajanja bliskih transportnih centara između skala. Dodatno razdvojeni stvarni lokalni vrtložni i harmonijski dio strain-a. Svi članovi su od jednog u. Nikakva pretpostavka singularnosti unutar izvoda.
* **OTVORENO:** ni cijena ν²Rδ na geometrijski manjim radijusima R_j nužno ne divergira, čak ni kad su prozori disjunktni. Ako su prozori ugniježđeni, ne zbrajaju se kao nezavisni. Treba dokazati dovoljan potpisani gubitak pri prijenosu iz starijih zona preko stvarnog rubnog Φ i njihove prostorne geometrije, ili opovrgnuti kandidatsku ogradu na pravom NS rješenju. Ne postoji opravdanje zaključka samo iz formalno dopuštenih skalnih brojeva.
* Sljedeći CORE audit: provjeriti sve četiri eksponentne ograde, Itô/zaustavljanje, lokalni Biot-Savart i harmonijski rad, znak/normu Γ iznad. NEMESIS: iz postojećeg punog vremenskog arhiva uzeti stvarne lokalne maksimume w (ne poistovjetiti s enstrofijskim udvostručenjem), izračunati mean-centered c, D,Dω, K_R, odvojene tlačne/adv. i viskozne rubove Φ. U tabeli zadržati razlučivost R po mreži, kvadraturu/dt, Galerkinov rezidual. Pratiti oba središta R i R/2, stvarne izlaze i ugniježđene presjeke. Puni periodični test ne certificira opći R³. Ako prozor ili radijus nisu razlučeni, označiti NOT RESOLVED, ne popravljati prag. U ovom izvještaju nije izveden novi DNS ili numerička validacija.
* **Cilj za proboj:** povezati potpisani lokalni Φ i točan naslijeđeni K kroz sve prelaske skala jedne putanje tako da se sva neograničena kritična obnova ne može sakriti u sve manjim prostorima. Ako se pokaže da se samo obnavlja poznata normalizirana ε-regularnost bez dodatne kontrole rubnih prijenosa, ne promovirati u dokaz. ¾D₃ ostaje netaknuto.

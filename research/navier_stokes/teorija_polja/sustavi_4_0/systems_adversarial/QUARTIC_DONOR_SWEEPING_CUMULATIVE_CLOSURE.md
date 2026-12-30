# DRNAS — zajedničko nošenje i udaljeni donori u punom kvartičnom izvoru F

30.12.2026. **GLOBAL REGULARITY — OPEN.** Nastavlja HELICAL_GEOMETRIC_LOW_SLOT_CLOSURE i HELICAL_TRIAD_THERMAL_LIFETIME. Ostajemo na istom kvartičnom F; ne uzimamo F′. Puni neforsirani 3DNS R³. Bez novih energetskih rezervi / ¾D₃ netaknuto. Pokrivamo i dio slučajeva u kojima su vanjske tri frekvencije usporedive, ali stvarni četvrti donor nije.

## 1. Svi stvarni donori u N

Za k=p+q:
    N̂(k)=−i(2π)^(-3/2) Π_k ∫ (û(p)·q) û(q) dp.
Nad svakom maskom u p,q vrijedi û(p)·q=û(p)·k, jer div u=0. Svaki n_i helicalno je projiciran puni N̂(k_i), pa je njegov F_i=det(...,n_i,...). Razdijeli njegov stvarni donor par bez resetiranja dinamike. Prethodno plaćene vanjske slotove zadržati kao disjunktni prvi izbor; ovdje dokazujemo gornje ograde za određene unutarnje donore na ostatku. Apsolutne ocjene cijelih podskupova mogu se koristiti i za njihove podskupove; no kod zajedničkog advective poništenja iz §3 mora se sačuvati sva tri slota, ne izuzeti jedan prije poništenja.

## 2. Udaljeni visoki donor par u N — čak kad su vanjska tri moda usporediva

K≤max_i r_i<2K, K=2^n k_* (fiksna referentna frekvencija), K≥k_*. Ako max(|p|,|q|)>P(K)≥4K, oba su >P(K)/2. Za taj dio stvarnog N:
    |N̂_far(k_i)|≤c |k_i| U_{>P(K)/2}≤c K U_{>P(K)/2}.
To slijedi Fourier Cauchy za donor produkt; puni Leray je kontrakcija. Dva vanjska u faktora su ograničena na r≤2K. Njihovi Fourier L¹ produkti daju ≤c K³ U. Stoga za F_i:
    ∫_{K}|F_i,far|dΠ ≤ c K⁴ U_{>P(K)/2} U.
C prefaktor |2r_o(r_b−r_a)|/μ≤2/ν; W normalizirani prefaktor (gα B₂+gβ B_C)/μ≤c_data(1+K/k_*) jer g≤ν^-2, α≤U₀/m_* na kasnim rekordima. B_C, B₂ su polinomski radijalni koeficijenti C i kvadratnog rada, ne omjer dijeljen s Ξ.

Važan kumulativni dyadički zbroj na ISTOM polju: ako P(K)=max(4K,k_*(K/k_*)^(d/2)), onda
    Σ_{K≥k_*} K^d U_{>P(K)/2}
      =∫ |û(r)|² Σ_{K:P(K)/2<r}K^d
      ≤ c_{d,k_*}∫ r²|û|²=c_{d,k_*}Z.
Geometrijski zbroj prije integralne sume; ne gubimo logaritamski faktor za rubni eksponent. Za C d=4, tj. P/K_* reda (K/k_*)². Za W d=5, tj. P/K_* reda (K/k_*)^(5/2). Oba su plativa iz običnog ∫ U Z, bez nepoznatog ∫M₃. Prethodno dokazana Σ_j K_C,j≤1/μ (disjunktna prijamna vremena) primjenjuje se jer je vanjski K fiksan za trijadu. Normalizirani W isto, nakon uniformne ograde g,α,β na prijamu. Ovaj unutarnji donor par može biti dalek i kad je n_i visok ili usporediv s vanjskim faktorima. 

## 3. Egzaktna zajednička korekcija malog advektora u sva tri F slota

Kod oštrog H_j reza, pomak k_i za mali ℓ može pogoditi njegov rub; ne proglasiti oštri komutator malim. Umjesto toga dajemo ALTERNATIVNU EGZAKTNU particiju CIJELE C bilance, koristeći iste već plaćene sektore i iste R_j,ε_j. Neka χ_R(r)=0 na r≤R_j/2,1 na r≥R_j, glatko između s |χ_R′|≤c/R_j. χ_ε(θ)=0 na θ≤ε_j/2,1 na θ≥ε_j, |χ_ε′|≤c/ε_j. Definiraj Ω_j=χ_ε∏χ_R(r_i) na miješanim trijadama. 
    1−Ω_j=(1−χ_ε)+χ_ε (1−∏χ_R).
Prvi dio podržan u već plaćenom θ≤ε_j, drugi u min r_i≤R_j. Obje težine ≤1, simetrične; egzaktno zbrajanje, ne dva troška. Iz istih C ograda i istog R_j izbora slijedi za Ω_j ISTA nužna cijena
    ∫_{I_j} P_{1,Ω_j} dt ≥ m_j/4+(ν/2)∫_{I_j}M₃.
Oštri H_j nije proglašen zatvorenim na svojim rubovima; novi glatki dokaz rekonstruira izvorno P₁ bez promjene definicija fizike. Za W zadržati i komplement Ω_j posebno u postojećoj W bilanci (C plaćanje ga ne plaća automatski).

Na Ω_j min r>R_j/2, pa obnovi stari toplinski bound s zajedničkom dobi d'_j=64 log X_j/(νR_j²) (faktor 4 samo zato što je minimalni radijus upola manji). Isti dokaz HELICAL_TRIAD_THERMAL_LIFETIME daje sumabilan stari potpis; nema resetiranja od a_j. Svi prijamni I_j ostaju isti/disjunktni.

Sada za svaki kvartet ℓ+p₁+p₂+p₃=0, s niskim advektorom b=û(ℓ), K≤max_i |p_i|<2K i sva tri |p_i|≥K/4, |ell|≤K/16. Ta zajednička oznaka ne ovisi o slotu i. U svim pomaknutim trijadama min r_i≥3K/16. Zato na dovoljno velikim K nijedan prethodno plaćeni daleki vanjski slot s L_p(K), p<1, nije prisutan u ovoj grupi: sva tri slota automatski ostaju zajedno. Uz R_j→∞ samo takvi veliki K ulaze u kasne rekorde. Daleki unutarnji donor par također ne preklapa se s malim advektorom. U i-tom F slotu k^(i)=(p₁,...,p_i+ℓ,...,p₃), ostala polja su u(p_j), a n_i iz N s advektorom b i advectiranim u(p_i). Za fiksno prijamno t, izvorno s, τ=t−s≥0, neka T_i bude kompleksna CORRECT trilinearna forma na k^(i): radijalni B_C ili g(t)(α B₂+β B_C), Ω_j, e^(−ντΣr²), i stvarne P_{s_i}(k_i) na sva tri vektora u(p_i). Vremenski indikatori 1_{t∈I_j,0≤τ≤d'_j} isti su za sve slotove. 
Tri advective izvora (s istim p_i i b) daju točno 
    Σ_i (−i b·p_i) T_i
      = Σ_{i=2,3} (−i b·p_i)(T_i−T_1),
jer Σ p_i=−ℓ i b·ℓ=0. Ovdje se zadržava puni helicalni/Leray projektor u T_i; ne pretpostavljamo da je blizak identitetu. Ovo je stvarno neuniformno nošenje niskim donorom, ne samo uniformni Galilejev pomak. Sva tri slota moraju biti zajedno na zajedničkom kvartetnom gateu. Ako dio izvora već plaćen zasebno, ovdje koristimo grupu kao alternativnu isplatu (ponovno razvrstaj disjunktno), ne uklanjati pojedini slot iz zbroja koji se poništava.

## 4. Frekvencijski komutator i kumulativna ograda

Na putu između k^(i) i k^(1) svi r_i između 3K/16 i 3K, pa P_s(k) ima derivaciju O(1/K). B_C=O(K²), ∇B_C=O(K); B₂=O(K³), ∇B₂=O(K²), iz punih cikličkih razlika. Na nosaču χ_ε′ imamo |r_b−r_a|≤c ε_j K; oba B_C i B₂ imaju taj faktor (vidi kompletne helicalne trijade), zato njihov produkt s ∇χ_ε=O(1/(ε_j K)) ostaje O(K) odnosno O(K²). χ_R′≠0 samo ako r~R_j; u usporedivom kvartetu tada R_j~K, pa ta derivacija O(1/K). Nema rasta iz pomičnog ruba. Derivacija toplinskog faktora daje O(ντK)e^(−cνK²τ). Sve uključuje stvarni helicalni projektor i njegovu razliku; g,α,β pripadaju vremenu t i ne diferenciraju se.
Slijedi
    |Σ_i (b·p_i) T_i|
      ≤ c |ℓ| |b| K² (1+νK²τ)e^(−cνK²τ) ∏|û(p_i)|
za C. Za W desno još faktor g(t)(|β|+α K), numerički i dimenzijski s fiksnom referencom. Ograda je iz MVT za simbol, ne iz glatkoće polja po k; ne traži se dodatna prostorna momentna norma u.

Drugi uređeni N član, visoki advektor i niski ADVECTIRANI u(ℓ), već ima faktor |ell| iz (û(p_i)·ℓ) û(ℓ), bez komutatora, i isti bound s običnim e^(-cνK²τ). Za zajednički kvartet s jednim niskim donorom, upravo ove dvije uređene opcije iscrpljuju donor položaj; nijedan niski advected nije preimenovan u advector.

Toplinska envelope po τ≥0 integrira se do c/ν nakon K² faktora. Zbog disjunktnih prijamnih prozora vrijedi isti bound kroz sve rekorde. Za današnji L cutoff na |ℓ|, Cauchy u preostala tri visoka faktora daje
    ∫_{p₁+p₂+p₃=−ℓ,comparable} ∏|û(p_i)|
        ≤ c K^(3/2) U_{S_K}^(3/2) ≤ c K^(-1/2)√U Z_{S_K},
S_K=[K/4,2K], konačan dyadički overlap ≤4 a.e. Low L¹ s jednim derivatom ≤c L^(5/2)√U. 
Stoga C ukupna cijena ≤c_data ∫Σ_K [L^(5/2)K^-1/2] U Z_{S_K}dt. Odaberi 
    L_C(K)=min(K/16,k_*(K/k_*)^(1/5)).
Tada konačna obična energetska cijena. 
Za W, na kasnom I_j imamo gα≤U₀/(ν²m_j), pa koristi
    L_W,j(K)=min(L_C(K),k_*(m_j/m_*)^(2/5)(K/k_*)^(-1/5)).
Tada L^(5/2)K^-1/2 (1+K/m_j) uniformno omeđen s fiksnim referencama; isti dyadički termalni envelope integriran po svim disjunktnim prijamnim vremenima daje konačnu W cijenu. 
Ni novi ∫M₃ ni nova energy rezerva. Rezultat se odnosi na četiri stvarna faktora, uključuje puni u i helicalni/pressure odgovor; ne tvrdi se da su ostali donori u N nevažni.

## 5. Reproducibilni gate

[audit_quartic_donor_sweeping.mjs](audit_quartic_donor_sweeping.mjs) izvršen točnim cjelobrojnim računom: PASS za 4.096 zajedničkih quartet poništavanja, 16.384 dyadička zbroja s d=4,5 i 26.793 radijalnih near-gap faktora. Kontinuirana simbolička derivacija i termalni integral izvedeni su analitički u §§3–4. Ovo nije DNS, niti neovisan vanjski audit.

## 6. Iscrpno razgraničenje i ostatak

Donor par u svakom n_i ili ulazi u daleki visoki par §2, ili ostaje ispod njegovog adaptivnog gornjeg praga. Na ostalom sa zajedničkim usporedivim visokim p_i:
- dovoljno nizak donor obuhvaćen je potpunom grupom advector/advected iz §§3–4;
- nulti ili granični frequency slučajevi su uključeni u glađu particiju, ne u umjetno pogodnu fazu;
- svi ostali, uključujući umjereno niski donor izvan L_C/L_W, usporedivu četvorku i neusporedive vanjske p_i izvan prethodnih plaćenih F slotova, ostaju u **OTVORENOM** ostatku. Za W i komplement Ω_j nije plaćen iz C rezultata. 
Ovo daje novu stvarnu konačnu cijenu za dio usporedivih visokih trijada, ne tvrdi da su sve usporedive četvorke eliminirane. Nužni svježi potpis preostalog C rada na svakom potpunom rekordu ostaje m_j/4+(ν/2)∫M₃−o(1) nakon disjunktnih plaćenih sektora. U registru su SAFE/UNSAT samo podklase koje ne mogu održati taj stvarni preostali potpis. Neovisni vanjski audit i univerzalna gornja ograda nisu gotovi. ¾D₃ netaknuto.

# FIELD — evolucija napajanja vrtložnosti i predznak tlačne zakrivljenosti

11.12.2026. Nastavak [FIELD-PACKET-INTERFACE-EXCHANGE](FIELD-PACKET-INTERFACE-EXCHANGE.md) i [FIELD-PRESSURE-CURVATURE-PATH](FIELD-PRESSURE-CURVATURE-PATH.md). Egzaktni identiteti glatkih nestlačivih NS polja jedinične gustoće bez sile; periodička numerika i analitički prijenos protuprimjera predznaka na R³. Nije dokaz globalne regularnosti.

## Identiteti

A=grad u, S=(A+Aᵀ)/2, Omega=(A−Aᵀ)/2, w=curl u, H=Hess p. D_t A=−A²−H+νΔA, D_t w=S w+νΔw, Omega w=0. Simetrizacija i produktno pravilo za J=w·S w daju

D_t J=|S w|²−w·H w+ν(2Δw·S w+w·ΔS w).

Integriranjem za glatka dovoljno opadajuća polja na R³ ili periodička polja: I'=A_s+B_p+νV, I=∫J, A_s=∫|S w|², B_p=−∫w·H w, V=∫(2Δw·S w+w·ΔS w). Niti B_p niti V nisu ovim identitetom prisiljeni na negativan predznak. Z=∫|w|²/2, P=∫|grad w|², Z'=I−νP, E'=−2νZ. Lokalni materijalni Z_i'=I_i−νP_i+∑_j Φ_ij, Φ_ij=ν∫_Γij w·∂_n w, Φ_ji=−Φ_ij. C_p i C_ν definirani rastavljanjem trakcije prethodnog rada: C_p=−(U_j−U_i)·∫p n_i/2, C_ν=ν(U_j−U_i)·∫S n_i. Pojedinačni tlačni H_ij i C_ij ovise o odabranoj konvenciji i konstanti tlaka; puni zatvoreni materijalni K_i proračun i ukupna pretvorba preko svih sučelja ne ovise o toj konstanti. K nije enstrofija.

## Egzaktni protuprimjeri i R³ prijenos

exact_pressure_sign.py računa koeficijente u Gaussovim cijelim brojevima i Fraction; integral normiran volumenom (2π)^3. Polja u=2∑[a cos(k·x)+b sin(k·x)], k·a=k·b=0.

Pozitivan B_p: k=(1,1,0), a=(1,−1,1), b=(1,−1,−2); k=(0,1,0), a=(0,0,−1), b=(1,0,1). A_s/vol=60, B_p/vol=176/5.
Negativan B_p: k=(1,−1,0), a=(−1,−1,1), b=(−1,−1,−1); k=(0,0,1), a=(−1,−1,0), b=(0,−1,0). A_s/vol=56, B_p/vol=−128/3.

Neovisna FFT kvadratura N24 reproducira vrijednosti u granicama 5e−14. Egzaktni račun koristi Fourierove koeficijente uhat(k)=a−ib, uhat(−k)=a+ib, what(k)=ik×uhat(k), fhat(m)=−∑_{k+l=m}(uhat(k)·l)(uhat(l)·k), phat(m)=fhat(m)/|m|² za m≠0; B_p/vol=∑_{k+l+m=0,m≠0}(what(k)·m)(what(l)·m)phat(m).

Za R³ uzmi periodički vektorski potencijal a0 (u je bez srednje vrijednosti), χ nenulta realna C_c^∞, χ_R=χ(x/R), u_R=curl(χ_R a0). U_R je C_c^∞ i div-free. A_R=χ_R A+O(R^−1), w_R=χ_R w+O(R^−1) u potpori O(R³); pogreške su O(R^1/2) u L². f_R=tr(A_R²)=χ_R² f+O_L²(R^1/2), f=tr(A²) ima nulti periodički prosjek jer je div u=0 i integracija po dijelovima. H_R=M f_R, M_ij=∂ij(−Δ)^−1, simbol −ξ_iξ_j/|ξ|², bounded L². Za svaki nenulti Fourierov k i g=χ², Plancherel + skaliranje daju R^−3||M(g(x/R)e^{ik·x})−m(k)g(x/R)e^{ik·x}||²_2 = konst ∫|m(k+η/R)−m(k)|²|ĝ(η)|² dη→0 dominiranom konvergencijom. Budući da f ima konačan broj modova bez k=0, H_R=χ_R² H+o_L²(R^3/2). Cauchy i periodičko usrednjavanje daju R^−3 B_p(u_R)→(∫χ⁴) mean(B_p density), R^−3 A_s(u_R)→(∫χ⁴) mean(A_s density). Dakle za dovoljno velik R oba predznaka postoje i među glatkim kompaktnim početnim poljima konačne energije na R³. Argument nije R³ DNS niti kvantitativna ograda potrebnog R. Neovisna recenzija izvoda još nije izvršena.

## Izvršeni numerički pokusi

Puni Fourier-Galerkin RK4, T³=[0,2π)^3, strogi 2/3 cut, T=.5, osam materijalnih paketa, kubična periodička interpolacija i površinska/volumenska kvadratura; početne konfiguracije seed0 i seed17 iz prethodnog rada. Izračun tlaka iz rotacijskog oblika; globalna dijagnostika na Eulerovoj mreži. U tablici A_s, B_p, νV i C su vremenski integrali, errI=|ΔI−∫(A_s+B_p+νV)|/|ΔI|, errZ=∑|ΔZ_i−∫Z_i'|/∑|ΔZ_i|, ne pogreška cijelog PDE rješenja.

| N | q | dt | ν | seed | ∫A_s | ∫B_p | ∫νV | ΔZ_grid | errI | errZ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|24|8|.025|.0001|0|52.5000473|−10.9113069|−.01263185|10.18429667|3.213e−5|4.526e−4|
|32|12|.0125|.0001|0|52.4983347|−10.9105885|−.01263011|10.18429895|7.966e−6|1.300e−4|
|32|12|.00625|.0001|0|52.4979065|−10.9104089|−.01262968|10.18429907|1.991e−6|1.237e−4|
|40|16|.0125|.0001|0|52.4983347|−10.9105885|−.01263011|10.18429895|7.966e−6|6.172e−5|
|32|12|.0125|.03|0|49.5729844|−10.8185893|−3.38999624|−2.95366669|6.663e−6|2.260e−4|
|32|12|.0125|.0001|17|497.7249667|52.5269492|−.38598462|130.74221197|1.861e−4|1.149e−3|
|40|16|.0125|.0001|17|497.7321884|52.5299901|−.38615434|130.74661343|1.557e−5|4.483e−4|

Na N40 seed0 integral 2∑C_p=.13143113, 2∑C_ν=.00450996, ΔK=.11387408; kod 5/8 paketa ΔK i ΔZ imaju suprotne predznake. Seed17 N40 integral 2∑C_p=.66695043, 2∑C_ν=.00217462, ΔK=.60142247. Seed0 N32 pri ν=.03, ∫C_p=.13590505, ∫C_ν=1.33317769 (ukupna pretvorba s faktorom 2), ΔK=−4.52917132. Pozitivan C_ν može značiti pretvorbu srednjeg gibanja i nije negativna disipacija. Na N32 seed0 ν=.0001 0/41 vremenskih uzoraka B_p>0, seed17 41/41; nije univerzalna klasifikacija. Sken 160 početnih polja (seed 20261211, 12 fiksnih niskih modova, slučajne amplitude projekcijom na div-free) daje 84 pozitivna i 76 negativnih B_p; to nije reprezentativna statistika svih fluida. Egzaktni dva primjera ne ovise o skenu.

Sljedeća meta: q=I/(2Z) i b=(I−νP)/(2Z). q'=(A_s+B_p+νV)/(2Z)−2q²+νP q/Z. ∫[b]_+ treba apriorno kontrolirati do mogućeg singularnog vremena (Z(t)≤Z(0) exp(2∫[b]_+)); identitet nije sam po sebi ograda. Energijska bilanca kontrolira ∫Z, ali ne ∫[b]_+; tlačni znak ne može biti pretpostavljen. Prioritet: geometrija smjera vorticnosti, vremenski integral pozitivnih/negativnih doprinosa i višeskalna kontrola. Core nije mijenjan. Numerika kratkog vremena, bez R³ DNS i bez neovisne validacije solvera.

Reprodukcijski arhiv DRNAS_FIELD_PRESSURE_STRETCH_2026-12-11.zip, SHA256 a18cf2514b4dafbd2333f6b807dfd14115de1e20017c5eb6bd0fd7f0b63d0171, ZIP CRC PASS; 13 datoteka: 3 Python skripte, 9 JSON izlaza, README. Arhiv isporučen u razgovoru, nije binarno prenesen u repozitorij. Primjer: python recharge.py --N 40 --q 16 --dt .0125 --nu .0001 --T .5 --seed 17 --out random40.json; python exact_pressure_sign.py; python pressure_sign_scan.py.

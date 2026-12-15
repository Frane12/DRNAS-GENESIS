# TAIL-RATE02 — globalni završni energetski defekt i nužna brzina disipacije

15.12.2026. | EGZAKTNO uz navedene pretpostavke; UVJETNO za jaki završni L² trag; GLOBAL_R3 OPEN. Polazni main ff78315f74bc300279cdd5622a82f12c4dee980f. Izvori [TAIL-GAP01](TAIL-GAP01.md), [RAW08](RAW-REVISION08.md), [DECAY10](VORTEX-DECAY10.md), [SHELL-BIRTH01](SHELL-BIRTH01.md), [issue 416](https://github.com/Frane12/DRNAS-GENESIS/issues/416). Ne tvrdimo bibliografsku novost.

## 1. Dvije ograde potpisanog toka iz pune jednadžbe

Glatko neforsirano solenoidalno NS rješenje na R³, ν>0, 0≤t<T<∞, fizički integrali, unitarni Fourier. E=||u||₂²/2, Y=||∇u||₂²=||curl u||₂². E'=-νY, E_*=lim E(t). Iz TAIL-GAP01 postoji slabi L² trag u_T; Δ=E_*−||u_T||₂²/2≥0. Za fiksni K, F_K=||Π_{≥K}u||²/2 ima limes E_*−||Π_{<K}u_T||²/2≥Δ. Puni N=-Π div(u⊗u) i ortogonalni rez daju F_K'=-J_low−νD_high s J_low=<Π_{<K}u,N>, D_high=||∇Π_{≥K}u||². Ukupni nelinearni rad nestaje.

U Fourierovoj konvoluciji, norma vektora produkta može se procijeniti s |k| |û(q)| |û(k−q)| u divergencijskoj formulaciji, a s |k−q| |û(q)| |û(k−q)| u advektivnoj. Cauchy i kontrakcija Leray:
    
    |Nhat(k)| ≤ (2π)^(-3/2) min(2E|k|, sqrt(2EY)).
    
Integriranjem po |k|<K, uz ∫|k|²=4πK⁵/5, volumen 4πK³/3, ||Π_low u||≤sqrt(2E):
    
    |J_low| ≤ min(C E^(3/2) K^(5/2), C1 E sqrt(Y) K^(3/2)),
    C=2/(π sqrt(5)), C1=sqrt(2/3)/π.

RHS integrabilan do T za svaki fiksni K iz energije i ∫Y<∞. Odbacuje se samo negativni viskozni član pri gornjoj ogradi porasta F_K, ne preokreće se stvarni predznak J_low. Nema pretpostavke atomarne koncentracije, monotonosti Y ili trajne radijalne varijance.

## 2. Točkasta i integrirana posljedica

Za τ=T−t, integriranjem prve ograde slijedi za svaki K>0

    Δ ≤ F_K(t)+ C E(t)^(3/2) τ K^(5/2)
      ≤ Y(t)/(2K²)+ C E(t)^(3/2) τ K^(5/2).

Ako Δ>0, E(t)>0. Odabir K^(5/2)=4Δ/[9 C E(t)^(3/2)τ] maksimizira 2K²[Δ−C E(t)^(3/2)τK^(5/2)], pa F_K(t)≥5Δ/9 i

    Y(t) ≥ c Δ^(9/5) E(t)^(-6/5) τ^(-4/5),
    c=(10/9)(4/9)^(4/5) C^(-4/5)=1.5867020375336487.

Uz A=∫_t^T Y(r)dr=[E(t)−E_*]/ν, E(r)≤E(t), integriranje daje
A≥5c Δ^(9/5) E(t)^(-6/5) τ^(1/5).

## 3. Jača druga ovisnost o malom defektu

Za svaki s∈[t,T): Δ≤F_K(s)+C1 K^(3/2)∫_s^T E(r)sqrt(Y(r))dr. Prosječenje po s, Fubini, F_K(s)≤Y(s)/(2K²) i ponderirani Cauchy (∫_t^T(r−t)²dr=τ³/3) daju

    Δ ≤ A/(2K²τ)+(C1/sqrt(3)) E(t) K^(3/2) sqrt(τ A).

Za A>0 i E(t)>0, minimum a/K²+bK^(3/2) je (7/3)a^(3/7)(3b/4)^(4/7) pri K^(7/2)=4a/(3b); a=A/(2τ), b=C1 E(t)sqrt(τA/3). Stoga

    A ≥ c2 Δ^(7/5) E(t)^(-4/5) τ^(1/5),
    c2=[(7/3)2^(-3/7)(3 C1/(4 sqrt(3)))^(4/7)]^(-7/5)
       =2.657090770961339.

Za A=0, gornja ograda daje Δ=0; za E(t)=0 fluid je nula nadalje. Za E(t)>0 obje ograde zajedno, s r=Δ/E(t):

    A/[E(t)^(3/5) τ^(1/5)] ≥ max(7.933510187668244 r^(9/5), 2.657090770961339 r^(7/5)).

Zadržati egzaktne izraze konstanti za stroge procjene; decimalni prikazi su zaokruženi. Ovo je jedan budžet, uzeti maksimum a ne zbroj. Dimenzije [E]=[Δ]=L⁵/t², [Y]=L³/t², [A]=L³/t, [J]=L⁵/t³. Obje ograde konzistentne.

## 4. Zaključak, protuprimjeri i granica

Ako liminf_{t→T}(T−t)^(4/5)Y(t)=0 ILI liminf_{t→T}[E(t)−E_*]/(T−t)^(1/5)=0, onda Δ=0, jaki završni L² trag iz TAIL-GAP01. To je globalni analog/proširenje jednog aspekta DECAY10 na defekt bez atomarne pretpostavke, ne zamjena njegove lokalne zbrojne ograde za atome. Ne tvrdi se da je svaka koncentracija atom. Skalarni model Y(t)=a(T−t)^(-4/5) integrabilan je i E(t)=E_*+5νa(T−t)^(1/5), pa sama energija ne proturječi potrebnom eksponentu (nije NS putanja). TAIL-GAP01 niz malih brzih perturbacija pokazuje zašto jaki L² ne daje H¹. RAW08 prag .116333027... ostaje uvjetan za regularnost; TAIL-GAP01 prag .581665136... daje slabiji zaključak. Ovdje nije izvedena apriorna gornja ograda S_K. Literatura za kontekst: [Leslie–Shvydkoy, Energy Measure](https://arxiv.org/abs/1705.04420); nije tvrdnja o novom teoremu u svjetskoj literaturi.

## 5. Reprodukcija, numerika i provenance

Lokalno izvršen check.py: 9000 Fraction regresija dvaju optimuma i vremenskog Cauchyja. Egzaktni polinomi (z≥0): 5−9z⁴+4z⁹=(z−1)²(4z⁷+8z⁶+12z⁵+16z⁴+20z³+15z²+10z+5); 3+4z⁷−7z⁴=(z−1)²(4z⁵+8z⁴+12z³+9z²+6z+3). To su algebraičke kontrole, ne formalna provjera PDE.

Četiri originalna ZIP-a iz ranijih lokalnih reprodukcijskih paketa rehashirana, SHA256 i CRC 4/4 PASS. TAIL-GAP01 CI artefakt 16814268662: 3 overlap panela s po 3 stanja; SHELL-BIRTH01 artefakti 16809202671,16810240195,16810245245: 3 countercontrol panela po 51 stanje. Dvije različite početne obitelji, ν=.003 i .01, rezolucije 72³/96³/128³, upareni dt. Nikakva nova DNS integracija, ne ponavlja se puni operator. Na T³ s prostornim prosjecima, zamijeni C K^(5/2) s 2 sqrt(2 Σ_{0<|k|<K}|k|²), C1 K^(3/2) s 2 sqrt(# {0<|k|<K}). Za konačni interval [a,b] iste nejednakosti vrijede za F_K(b), ne za nepoznati Δ; A=(E(a)−E(b))/ν za egzaktni Galerkin. U podacima A je numerički proxy, ne intervalno certificiran. 11520 uparenih prozora×rezova, dvije nejednakosti po paru, 3789 pozitivnih porasta; nula uzorkovanih kršenja i nula negativnih energetskih padova. Maksimalni omjer porasta/prva ograda .0005575143838687381; rep/druga ograda .06906802854671898. Vrlo grubo, ne prediktivni holdout i ne pogreška PDE. Lokalni source SHA256 d62c2e849ec46f2c9165b4fcb773540eb9069aef96e284808848b31f2bcdc3bd; lokalni JSON SHA256 4afc53efef89d1715ccef1e2b278af3e500ed8ada1118c04e55eb351a9583348. Udaljeni replay registrirati samo za navedena četiri mala ZIP-a, bez ponavljanja NS09 ili BIRTH01. CI nije proveden samom registracijom.

## 6. Globalni pregled i odluka

Inventar 8288 tree entries (nije potpun audit sadržaja), 180 workflow datoteka, 30 posljednjih runova SUCCESS, nijedan queued/in_progress u početnoj provjeri, 40 otvorenih PR-ova prve stranice. Pročitani RAW08, issue 416, TAIL-GAP01, SHELL-COHERENCE02, DECAY10, SHELL-BIRTH01, EXIT63_PENDING, NS-SAT opis i MathPhy workflow; raniji 2.6 dokumenti locirani i naslovne sinteze uspoređene, ne ponovno cijeli dokument. Parent 6.14R SHA provjeren. Pretraženi stariji razgovori, ali potpuni originalni 2.03/2.22 i noviji EXIT certifikati nisu pronađeni i ponovno reproducirani u ovom ciklusu. EXIT68 PR 413 ostaje otvoren. Native SAT/MATH/NHC postoje kao odvojene rute, nisu izvršene: za ove kontinuumske implikacije nema nove verificirane konačne kodifikacije i ne treba pokretati nepovezane native testove. Sljedeći prioritet je kritična ograda za Δ=0 uz moguć rast H¹, izravno na signed S_K/lifetime jedne proizvoljne putanje (RAW08), ne dodatne varijante samo energetskog defekta. H12, FT31-I, EXIT_R3, GLOBAL_R3 OPEN. 6.15R lokalni PDF nasljednik 1284 stranice, 462 oznake, sve tri nove stranice vizualno provjerene; tri uzorka parent stranica pixel-identical. Binarni prijenos nije izvršen. Bez proof admissiona.


## Završni CI audit i kasnija konstanta
[Run 49416909609](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49416909609), job 152106775087 SUCCESS; 9000 racionalnih kontrola, 11520 uparenih prozora, nula kršenja. Izlazni ZIP 16819952902 digest iz Actions metapodataka, nije ponovno neovisno hashiran. [Audit](../evidence/TAIL-RATE02/audit.json). STRESS-COV01 dokazuje manji C_new=(√2/3)C i odgovarajući jači c_new=2.8958788225… uz nepromijenjene eksponente i zaključak. Stara ograda ostaje valjana. R³ OPEN.

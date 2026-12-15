# EXIT-WINDOW01 — izlaz na vremenskom prozoru iz bilance pogreške

15.12.2026. | EGZAKTNO: interpolacija i energijska procjena. UVJETNO: izlaz iz glatkog prefiksa. GLOBAL_R3 OPEN. Polazni main 277a89dcd6d3b0dfc00a16e89c28cf51d91c0dec. Nastavak [STRESS-ANGULAR03](STRESS-ANGULAR03.md), [STRESS-MEMORY02](STRESS-MEMORY02.md), EXIT63 i [RAW08](RAW-REVISION08.md); nije tvrdnja bibliografske novosti.

## 1. Oštra interpolacija s punim repom

Na fizičkom R³ koristimo unitarni Fourier i X(v)=(2π)^(-3/2) ∫ |ξ|^(-1)|vhat(ξ)| dξ. Faktor je obvezan za ovo normiranje: tada Fourierova konvolucija i kritični prag koriste isto normiranje. Neka M=||v||₂, G=||grad v||₂. Za a,b>0, Cauchy daje (∫r^(-1)|vhat|)^2 ≤ (a M²+b G²) ∫r^(-2)/(a+b r²) dξ = (a M²+b G²) 2π²/√(ab). Izbor a/b=G²/M² daje

    X(v)^2 ≤ M G/(2π).

Ako M ili G nestaje, v=0 kao L² funkcija na R³. Oštrina u H¹: |vhat|=C/[r(a+b r²)] uz imaginarnu neparnu jediničnu polarizaciju okomitu na ξ; vrijednosti na osi proizvoljne. To obuhvaća sve frekvencije, ne periodičke ljuske. Dimenzije M=L^(5/2)/t, G=L^(3/2)/t, X=L²/t. Bez faktora (2π)^(-3/2) konstanta je 2π u ogradi nenormirane Fourierove χ⁻¹ norme ≤ 2π√(MG).

## 2. Relativna energija

Neka je u glatko neforsirano solenoidalno NS rješenje na [a,b] u R³ s dovoljnim padom, p glatka solenoidalna aproksimacija, f=p_t−νΔp+Πdiv(p⊗p). e=u−p. Testiranje jednadžbe e s e uklanja advekciju u·grad e i daje (1/2)y'+νg² = −∫e·S_p e−<f,e>, y=||e||₂², g=||grad e||₂. Neka A(t)=∫_a^t α(s)ds, α≥||S_p^-||∞,op≥0, F≥||f||₂≥0. Za verificirani M(a)≥||e(a)||₂ rješavamo M'=αM+F. Gronwall (regularizacija sqrt(y) na nuli) daje ||e(t)||₂≤M(t). Integracija daje ∫_a^b g²≤M(b)²/(2ν); jače, ∫ exp(-2A)g²≤exp(-2A(b))M(b)²/(2ν). Potonja slijedi iz (exp(-2A)y)' i (exp(-2A)M²)'=2exp(-2A)FM. M, α, F moraju biti rigorozno ograđeni za puni prostor i cijelo vrijeme, ne samo uzorke. Nema pretpostavke predznaka nelinearnog toka između skala.

## 3. EXIT na prozoru

Neka je β neovisno dokazan strogi small-data prag u normi X; ovdje konzervativno β=ν (Lei–Lin, CPAM 64 (2011) 1297–1304, doi:10.1002/cpa.20361; standardna Fourierova konvolucijska procjena X'≤−(ν−X)X¹ u našem normiranju). Za H¹ podatak X<ν daje globalni nastavak; (X⁰)²≤X X¹, ||u||∞≤X⁰, standardna H¹ energijska procjena i Gronwall kontroliraju H¹ na svakom konačnom vremenu. Ne prenositi ranije 2ν ili 200ν/77 bez neovisnog teorema i provjere normiranja.

Neka P(t)≥X(p(t)) bude certificirani omotač, m=(β−P)_+. Ako X(u(t))≥β gotovo svugdje, na m>0 slijedi X(e)≥m. Interpolacija daje m⁴≤M²g²/(4π²). Zbog M neopadajućeg, nužno ∫m⁴≤M(b)^4/(8π²ν). Dakle stroga obrnuta nejednakost jamči skup vremena pozitivne mjere s X(u)<β. Jači test, ako M>0 gotovo svugdje na m>0:

    ∫_a^b exp(-2A) m⁴/M² dt > exp(-2A(b)) M(b)²/(8π²ν).

Na m=0 integrand se definira kao 0; ako M=0 i m>0 na skupu pozitivne mjere izlaz je već utvrđen. Konstantni margin m≥δ>0 tijekom h=b−a daje jednostavan dovoljan uvjet M(b)<δ(8π²ν h)^(1/4). Ne treba fiksirati točan terminalni trenutak niti zasebno certificirati visoki rep pogreške u jednoj točki; on je kontroliran integriranom H¹ pogreškom. Norma P aproksimacije mora obuhvatiti cijeli rep, a verificirani glatki prefiks mora pokriti cijeli prozor. Ako se koristi Leray–Hopf relativna energija, eventualni restart ne dokazuje regularnost prije njega; taj prijenos nije ovdje certificiran. Dimenzije ∫m⁴=L⁸/t³, M(b)^4/ν=L⁸/t³. Ovo je dovoljan uvjet, nije nužan ni numerička predikcija.

## 4. Provjere i status

Lokalni check.py: 9000 egzaktnih Fraction regresija (AM–GM, pozitivne kvadrature, teleskop omotača); 15 radijalnih Fourierovih kvadratura na cijelom R³ (5 skala, H¹ ekstremizator i 2 Gaussova profila s transverzalnom polarizacijom). Maksimalni defekt omjera ekstremizatora 4.440892098500626e-16; isto je najveće prekoračenje zbog zaokruživanja, unutar fiksirane tolerancije 1e-10. Nema DNS evolucije, nema intervalnog certifikata kvadrature, nema neovisne stručne recenzije. Izvor SHA256 1dfca17f5f8b9c2d8f0abacfa7a62be9c8db6c98f6f7ea429168f73ccc9270c7; rezultat 5fa070e1dd1ef5a08d6253dab6bcda9fe1c554e7020c2850b35ffc9aa5e04394. Sljedeće pribaviti puni rezidualni omotač i P za trogaussovski podatak (A=.2, ν=.08), bez izmišljanja terminalnih normi. Raniji EXIT02/03/31 i EXIT66–69 paketi identificirani iz razgovora, ali potpuni originalni ZIP-ovi nisu pronađeni pretragom Library; prijavljene vrijednosti nisu neovisno potvrđene. Oba 2.6 dokumenta i plan 11.12. pronađeni kao tekstualni isječci; nije potpuna recenzija. Native SAT/MATH/NHC NOT_RUN; nema novog proof admissiona. Glavni RAW08 uniformni S_K, H12, FT31-I, EXIT_R3, GLOBAL_R3 ostaju otvoreni.

## 5. Provenance i odluka orkestratora

Pregledano 20 zadnjih runova, prva stranica 100 otvorenih PR-ova, 184 workflow datoteke, bez aktivnih i queued poslova pri početnoj inventuri. Native konfiguracije mathphy-freedom.yml i ns-sat-orchestrator.yml s mostovima postoje, ali njihovo novo izvršenje nije potvrđeno niti pripisano ovoj lemi. Pročitan issue416, RAW08, EXIT63_PENDING, PR413 EXIT68 sažetak, GLOBAL_SYNTHESIS (173 čvora), STRESS-ANGULAR03 i registracija. Nije potpuni audit svih povijesnih PR-ova ili arhiva. STRESS-ANGULAR03 run 49444163294, job 152200861370 SUCCESS; 9000 Fraction, 24+36+12 dijagnostika, max Fourier defekt 6.072927755020416e−15, 0 kršenja; output digest iz metapodataka, ZIP nije neovisno rehashiran. Novi worker ponavlja male lokalne provjere bez DNS evolucije; CI registracija nije potvrda završetka. Odabrana alternativna EXIT grana jer ne zahtijeva pointwise H¹ pogrešku u fiksnom završnom trenutku; ne potiskuje univerzalni RAW08 prioritet. [6.19R PDF manifest](../EXIT_WINDOW01_PDF_MANIFEST.json), lokalne binarne datoteke, nisu prenesene.


## Završni CI audit
[Run 49452381439](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49452381439), job 152228764641 SUCCESS. 9000 Fraction checks, 15 radial quadratures, max extremizer defect 4.440892098500626e−16. Artifact 16839205565, digest from Actions metadata; output ZIP not independently rehashed. [Audit](../evidence/EXIT-WINDOW01/log_review01.json). This does not certify the trogaussian prefix or actual restart. Follow-up [EXIT-WINDOW02](EXIT-WINDOW02.md) adds squared-energy criterion and a tensor-residual adapter.

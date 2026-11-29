# DRNAS GENESIS 0.36.0 — Product Gauge & Higgs Discovery

Nadogradnja stvarnog GENESIS 0.35.0, NHC 0.2.0, NEMESIS i Memory Firewall. Dodan ulaz `product_gauge`: 16 od 34 ulaza ima registriran NHC verifier. Izvorni YM paketi i prethodni moduli ostaju sačuvani. Nije završena potpuna YM/CORE integracija.

## Pokretanje

U direktoriju `DRNAS_GENESIS_0_13`, Python 3 i SymPy (postojeći requirements.txt):

```
python run_all.py product_gauge example_product_up.json --seconds 20 --memory proof.sqlite
python run_all.py product_gauge example_product_forbidden.json --seconds 20
python run_all.py product_gauge example_product_portal.json --seconds 20
python run_all.py product_gauge example_product_higgs.json --seconds 20
python run_all.py product_gauge example_product_bad.json --seconds 20 --nemesis-seconds 3
python run_all.py product_gauge example_product_up.json --memory proof.sqlite --memory-only
python benchmark_product_036.py --part direct
python benchmark_product_036.py --part integration
python benchmark_nhc_deep.py
```

`product_engine.py` je sirovi generator; samo `run_all.py` daje NHC izlaz, s `physical_validation=false`. Za audit kandidat je vezan uz cijeli zadatak putem SHA256 i prolazi strogu shemu, ne samo hash. Mala nadogradnja raspakira se preko čiste 0.35.0 kopije.

## Ulaz i precizna tvrdnja

`mode=sector` uz `fields`: lista 1–4 različita polja. Svako je objekt s `name`, `su3`, `su2`, `q`, `power`. Reprezentacije `+1` fundamentalna, `-1` dualna, `0` singlet. `q=6Y` (cijeli broj između -24 i 24), `power` pozitivan cijeli broj. Ukupni stupanj do četiri, najviše 384 monoma. Komponente su nezavisne komutirajuće formalne varijable; dualna skalarna varijabla smije se naknadno identificirati s kompleksnim konjugatom. Polja se ne prepoznaju po imenu nego po zadanom matematičkom ulazu. Nije implementiran Grassmannov produkt ni Lorentzov indeks.

Indeksi komponenti su leksikografski parovi (boja, slabi izospin), od nule; singlet ima jednu komponentu. Baza sektora je kartezijev produkt svih `combinations_with_replacement(range(d),power)` po poljima redom. `basis` je lista racionalnih vektora u toj fiksnoj bazi. `nullity` je egzaktna dimenzija prostora invarijanti unutar tog sektora. Prazna baza je pozitivan dokaz da nema nenulte invarijante u specificiranom prostoru, ne globalni no-go. 

`mode=check` dodatno traži `candidate` nenulti racionalni vektor u istoj bazi. `GAUGE_POLYNOMIAL_INVARIANT` je potvrda svih generatora; `GAUGE_POLYNOMIAL_REFUTED` sadrži nenulti racionalni koeficijent varijacije (indeks generatora, indeks monoma, koeficijent). Generatori redom: U(1), zatim svi off-diagonalni Eij za sl(3) i sl(2) u redoslijedu n,i,j, pa Cartanovi Eii-E(i+1)(i+1) za sl(3) i sl(2). Kompleksifikacija Liejeve algebre daje racionalne uvjete za polinome. Na bezderivacijskim monomima unutarnja infinitesimalna invarijantnost je točkasti uvjet; ne tvrdi se invarijantnost derivacijskih operatora ni globalna topologija baždarne grupe. Za stvarni realni Lagrangian treba dodati Hermitski konjugat gdje je potrebno.

`mode=higgs` traži racionalne `m2` i `lambda` uz lambda>0. Stipulirani potencijal V=m2*r+lambda*r², r=H†H>=0. Certifikat: r minimuma, V minimuma, 4 svojstvene vrijednosti Hessiana u kanonskim realnim koordinatama H=(h1+i h2,h3+i h4)/sqrt(2), dimenzija nenarušene EW Liejeve algebre. Za m2<0, r=-m2/(2 lambda), Vmin=-m2²/(4 lambda); Hessian ima tri nule i -2m2; dimenzija 1 (generator T3+Y na reprezentantu H=(0,sqrt(r))). Za m2>=0 r=0; dimenzija 4; Hessian m2 puta identitet. Boja ne djeluje na H. Ovo je algebraički minimum klasičnog potencijala, ne kvantna analiza spontanog narušenja, mjerenje mase ni certifikat fizikalne stabilnosti. lambda<=0 zasad se odbija kao nepodržan ulaz, ne tvrdi se opći rezultat o tom režimu.

## Kako automat radi

Generator `product_engine.py` iz svih monoma prvo eliminira one nenultog U1 ili Cartanovog tereta. Na ostatku sam konstruira jednadžbe generatora, rješava egzaktni nul-prostor. Ne dobiva gotove kontrakcije ni popis dopuštenih interakcija. `product_catalog.py` generira sektore materijskih polja. U priloženom benchmarku očekivani rezultati su kontrola, nisu ulaz generatora.

Auditor `audit_product.py` ne importira generator. Gradi pune reprezentacijske matrice i djeluje na svim eksponentima, bez težinskog prefiltra; potvrđuje A B=0, rank(B)=broj stupaca i rank(A)+broj stupaca=N. Dakle provjerava i potpunost baze, ne samo svaku invarijantu. Za Higgs provjerava egzaktni donji rub potencijala, Hessian i rang djelovanja generatora na vakuumu. Generator i auditor dijele definiciju ulaza i SymPy; ovo nije provjera treće strane.

`product_nemesis.py` trećim putem (simbolička diferencijacija i Kroneckerovi produkti) traži nenulti koeficijent za predloženi invariantni polinom. NHC mora provjeriti svjedoka. U staroj izlaznoj shemi `nemesis.tested_points` za taj ulaz broji pregledane generatore, ne točke. Vremenski budžet NEMESIS-a je kooperativan (provjera između generatora); inicijalna simbolička priprema može ga prekoračiti. Generator i verifier dispatcher ograničava zasebnim procesom. Memory Firewall ponovno certificira svaki spremljeni dokaz i ne vjeruje statusu iz baze. Nova adaptivna politika ili transfer među različitim sektorima nije dodana; ranije sposobnosti ostaju u kodu.

## Rezultat

Katalog jedne generacije (lijevi Weyl zapis), uz zadane SM reprezentacije: Q=(3,2,1), Uc=(dual3,1,-4), Dc=(dual3,1,2), L=(1,2,-3), Ec=(1,1,6), H=(1,2,3), Hb=(1,dual2,-3); zadnja komponenta q=6Y. Od 30 sektora (15 parova, H ili Hb) samo QUcH, QDcHb i LEcHb imaju nenultu unutarnju invarijantu, svaki dimenzije jedan. To rekonstruira interne kontrakcije poznatih Yukawinih članova; spinori i fermionska statistika nisu implementirani. Ni hipernaboji ni materijske reprezentacije nisu izvedeni. U 15 sektora kvadratnih komutirajućih materijskih polja bez H nema invarijante. Ovaj rezultat sam ne predstavlja dokaz o svim fermionskim masama, npr. ne uključuje dodatna polja ili više dimenzije operatora.

Sektori H/Hb daju H†H i (H†H)^2. Hipotetski skalar S=(3,1,-2), Sb dualni, daje dopušteni portal (H†H)(S†S). Mješoviti sektor dva dubleta H i K s istim nabojima (po jedan H,Hb,K,Kb) ima dimenziju dva, npr. produkt normi i |H†K|². To je poznata invarijantna algebra, ne tvrdnja o novim česticama. Epsilon kontrakcija tri različita obojena fundamentalna polja je dopuštena kad je ukupni naboj nula; identična komutirajuća polja poništavaju antisimetričnu kontrakciju.

Simetrija ne određuje numeričke Yukawine koeficijente, spregu g, masu ili lambda. Ne tvrdi se izvođenje punog Standardnog modela, anomalija, renormalizacije, kvantnih korekcija, Yang–Millsova masenog procjepa ili empirijska potvrda. Izbor grupe, reprezentacija, prostora polinoma i gornjih granica pretrage je razvojna odluka. NHC nije dokazano bezgrešan.

## Testovi

Novi egzaktni ciklus: 616/616 (90 sektora, 500 mutacija certifikata, 8 valjanih kandidata, 8 NEMESIS refutacija, 6 Higgsovih provjera, 4 nevaljana ulaza). `product_036_direct_results.json` čuva svaku kontrolu, ulaze sektora, certifikate i rezultate 30 kubnih sektora. Prvi integracijski ciklus prekinut je izvršnim ograničenjem; dovršeni odvojeni ciklus evidentira se zasebno. Testovi su razvojni i sintetički; srodni sektori i mutacije nisu međusobno neovisni znanstveni eksperimenti.

Dovršeni procesni ciklus 11/11: upis i ponovno dokazivanje, izmijenjeni zadatak, prazan sektor, trovanje memorije i ponovna sinteza, NEMESIS, Higgs i replay, ručni audit te nedovoljni budžet. NHC Deep regresija 436/436. Ukupno 1063/1063 (627 novih + 436 regresijskih); ostali stariji regresijski ciklusi nisu ponovljeni. Nije proveden novi benchmark adaptivnog učenja.

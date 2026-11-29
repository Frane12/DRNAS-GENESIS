# DRNAS GENESIS 0.40.0 — Renormalization Discovery

Nadogradnja stvarnog izvornog GENESIS 0.39.0. Novi `rg` ulaz ima NHC adapter (20/38 ulaza). Generator, zasebni auditor, NEMESIS i Memory Firewall uključeni. Potpuna YM/CORE integracija ostaje otvorena.

## Pokretanje

U `DRNAS_GENESIS_0_13`:

```
python run_all.py rg example_rg_sm.json --seconds 10
python run_all.py rg example_rg_alternative.json --seconds 10 --memory proof.sqlite
python run_all.py rg example_rg_alternative_four_copies.json --seconds 10
python run_all.py rg example_rg_af_failure.json --seconds 10
python benchmark_rg_040.py --part direct
python benchmark_rg_040.py --part integration
python benchmark_mass_039.py --part direct
```

Manju nadogradnju raspakirati preko čiste 0.39.0 kopije. Za novi modul dovoljna je standardna Python biblioteka. NHC PASS znači verificiran matematički iskaz u navedenom modelu, ne prihvaćanje fizikalne teorije. RG_REQUIREMENT_REFUTED je verificirano opovrgavanje traženog uvjeta. Raw generator nije ovlašten objavljivati dokazane tvrdnje.

## Definicije i granice

Redoslijed sektora u certifikatu je U(1)_Y, SU(2), SU(3). Koristi se negutovski hipernaboj Y=z/(2h), s H nabojem +1/2 (h>0). `spectrum_task` je valjani check ulaz prethodnog modula; sve zadane anomalijske uvjete treba zadovoljiti. `copies` = cijeli broj 1–12 identičnih kopija fermionskog sadržaja, ne Higgsova dubleta. Jedan kompleksni bojno neutralni Higgsov dublet. Pretpostavlja se fiksni, aktivni sadržaj u cijelom intervalu, kanonska normalizacija i četverodimenzionalna jednopetljna perturbacijska teorija. Nema pragova masa. Ne izvodimo petljni dijagram od prvih načela; poznato pravilo za beta-koeficijente je ulaz u automat.

beta_i = b_i g_i^3/(16*pi^2). b_i = -(11/3)C_A + (2/3)sum_Weyl T_i + (1/3)sum_complex T_i. T_i uključuje multiplicitet ostalih grupa; fundamentalni neabelov T=1/2, a abelov T=Y^2. Izvor: JHEP 07 (2020) 071, dodatak A, jednadžbe A.1–A.4, https://inspirehep.net/files/f0d304ad7be409979525d0035594aa08 ; standardni kontrolni b=(41/6,-19/6,-7).

alpha_i=g_i^2/(4*pi), A_i=1/alpha_i, tau=ln(mu/mu0)/(2*pi). Formalno A_i(tau)=A_i(0)-b_i*tau. Input `inverse_alpha0` je lista triju pozitivnih racionalnih brojeva, `tau_end` nenegativna racionalna duljina, `inverse_floor` pozitivan racionalni prag, ne veći od početnih vrijednosti. Racionalni brojevi mogu biti cijeli brojevi ili tekst n/d. `require` je analysis, af, window ili both. AF znači strogo negativni b_2 i b_3 samo na vodećem redu. Window znači A_i(tau)>=inverse_floor za sve tau u zatvorenom intervalu; zbog afinosti dovoljno provjeriti rubove. Formalni prag za b>0 je (A0-floor)/b, formalni Landauov pol A0/b; null znači nema budućeg prijelaza tog tipa za b<=0. Negativan formalni A nije fizička vrijednost sprege. Položaj pola nije pouzdano fizikalno predviđanje, a ni uvjet alpha<=1/floor ne jamči točnost perturbacijskog razvoja. NHC potvrđuje samo egzaktno računanje u ovom modelu.

Generator računa indekse iz dimenzija reprezentacija; zasebni auditor zbraja cijele indekse i koristi zajedničke nazivnike; dodatna kontrola zbraja kvadrate svojstvenih vrijednosti dijagonalnih generatora po stvarnim komponentama multipleta. Dijele teorijske pretpostavke i parser; nisu tri neovisna izvođenja kvantne teorije. NEMESIS traži nevaljan zahtjev na rubu intervala ili b>=0 za neabelov sektor. Dokazni sadržaj ima strogu shemu, hash zadatka i ponovnu provjeru pri čitanju iz memorije.

## Rezultati

Ranije certificirani spektri 54/4/196 za 4/5/6 multipleta ponovno su auditirani. Za svaku dodjelu ispitane su 1,3,6,12 identičnih kopija, ukupno 1016 modelskih postavki. Isti ilustrativni ulazi A0=(98,30,8), tau_end=5, floor=5 (alpha<=0.2). Nisu fit mjerenjima niti prognoza stvarne energijske skale bez mu0. Tablica prolaza oba uvjeta:

| Kopije | 4 multipleta /54 | 5 multipleta /4 | 6 multipleta /196 |
|---|---:|---:|---:|
|1|54|4|196|
|3|12|4|152|
|6|0|0|0|
|12|0|0|0|

Sva četiri prethodno certificirana spektra koji dopuštaju puni generički Yukawin rang prolaze oba uvjeta za 1–3 kopije. Za sve četiri dodjele egzaktno pregledano 1–12 kopija: pri četvrtoj je b_2=5/6>0, dakle gubi se vodeća SU(2) AF. To nije dokaz da svaka teorija mora imati tri generacije. Riječ je o dvije strukture i njihovim konjugacijama boje, ne četiri dokazano različite fizikalne teorije. Za tri kopije dvije strukture daju b_Y=15/2 odnosno 37/6, zajedničke b_2=-7/6, b_3=-3. Za SM b_Y=41/6, b_2=-19/6, b_3=-7.

Testovi: 8804/8804 izravnih kontrola (1016 beta/flow, 1016 zahtjeva, 1016 NEMESIS kontrola s 594 opovrgavanja, 5681 mutacija, 48 dodatnih copy-boundary kontrola, 11 analitičkih, 11 nevaljanih ulaza, 2 budžetske, 3 upstream spektra). 12/12 integracijskih kontrola (stvarni dispatcher, audit, memorija, trovanje, različiti zadatak, mali budžet). Ponovljeno 2567/2567 izravnih provjera mass 0.39. Ukupno 11383/11383 dovršenih kontrola; nisu međusobno neovisni znanstveni eksperimenti. Nisu ponovno izvršeni svi stariji testovi; nova adaptivna politika nije dodana. Nisu uključeni dvopetljni članovi, Yukawina i skalarna RG evolucija, stabilnost Higgsova vakuuma, pragovi masa, UV dovršenje ili eksperimentalna održivost. Nema tvrdnje o novosti spektara.

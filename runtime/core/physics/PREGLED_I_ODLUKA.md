# Završni pregled i odluka o fuziji

27. studenoga 2026. Ovaj pregled razlikuje sadržaj arhiva, današnja ponavljanja i neovisne provjere. Naziv projekta i ambicija nisu dokaz znanstvene novosti.

## Obuhvat

Sadržajno je obrađena 1.161 dostupna datoteka/paket (1.099 različitih SHA-256 sadržaja), 30.918 pojavljivanja tekstualnih članova i 19.486 različitih tekstualnih sadržaja. Obrađeno je 1.054.134 redaka CSV sadržaja, bez ponovnog brojanja sadržajno identičnih datoteka. To su retci različitih protokola, ne milijun neovisnih znanstvenih pokusa. Tekstovi su strojno pročitani i indeksirani; ključne aktivne grane dodatno su ručno pregledane u kodu i zapisima.

Pregledane su metapodatkovne stranice posljednjih 100 GitHub pokretanja u svakom od repozitorija Frane12/DRNAS-SAT i Frane12/AndroidGameTest te potpuni logovi šest odabranih poslova. Nisu ponovno provjerena sva 914 i 9.140 povijesnih pokretanja koja ti repozitoriji prijavljuju. Tri velika SAT paketa s dokazima imaju uključene dostupne zasebne sažetke, a nisu preuzeti cijeli; izostavljene su i aplikacijske, grafičke i privatne potpisne datoteke nepovezane s ovom fuzijom. Točan popis je `evidence/scope_exclusions.json`. Ne tvrdimo da je svaki povijesni dokaz ponovno verificiran.

## Što rezultati opravdavaju

| Grana | Što je stvarno zabilježeno | Odluka za objedinjavanje |
|---|---|---|
| CORE + operatori | Postojeći C++ solver, original-model provjere, egzaktni operatori i dodatne kontrole; novi lokalni regresijski test prošao | Zadržan kao temelj i konačni provjerivač konačnih operatora |
| REGIONAL5 | Na panelu 18 instanci: sve CORE varijante 4 riješena; Kissat 7, CaDiCaL 6; 0 pogrešnih rezultata u sažetku | Nije dokaz općeg probijanja granice; UNKNOWN ostaje otvoren |
| PCMAX konferencijski panel | DRNAS 40 certificiranih UNSAT od 100 ukupno; Kissat/CaDiCaL 54 certificirana odgovora, uključujući SAT; CP-SAT 56 prijavljenih, 40 certificiranih modela u tom protokolu | Strukturna snaga ostaje korisna; nije potpuni SAT solver za taj panel |
| GLOBAL LEARN X47, 26.11. | 80 izvornih SAT instanci × 2 ponavljanja, oba kandidata 160 provjerenih modela. Kandidat PAR2 0,510637 s, osnovica 0,499603 s; nije promoviran | Učenje se ne proglašava napretkom samo zato što je treniranje završilo |
| GENERAL10 CI | Jedan pregledan shard pada s `TypeError: one() missing 2 required positional arguments: 'n' and 'm'`; svih 10 shardova i agregacija imaju failure | To je neuspjeli eksperimentalni protokol, ne UNKNOWN ili dokaz solverove slabosti; nije tiho uključen kao uspjeh |
| YM54 | 1.365 Paulijevih četvorki, 30 antikomutirajućih skupova; rekonstrukcija uz zadanu disperziju | Izvorni kod ponovno izvršen i njegov rezultat stvarno prenesen CORE-u |
| YM86 | Lorentzov stres: rang 9 za 10 komponenti; kosmološki model rang 4 za 5 parametara | Prenesena pouka o neidentificiranim parametrima; dodatna simulacija ne uklanja isti nulprostor |
| DG5 | 793 grube specifikacije, 392 prolaze uzorkovanu stabilnost, 272 rani uvjet, 107 ilustrativni BAO/rast prag; zatim 294 preciziranja | Oba koda ponovno izvršena. Pragovi nisu opservacijski intervali pouzdanosti ni dokaz tamne tvari |
| K07 | 1/α ≈ 136,43564069 u danom modelu; bez ulaza o mionskom trajanju ostaje kontinuum | Izvorni račun ponovljen. Podrijetlo brojke nije objašnjeno iz prvih načela |
| RC5 | Memorija: utility 18,6052, adaptivna metoda 18,9915; oko 10,97 prema 21,47 DP poziva. Upareno 0 pobjeda, 55 izjednačenja, 5 poraza prema adaptivnoj metodi | Prenesena infrastruktura izbora, uz eksplicitan kompromis kvalitete i troška; jedan zamrznuti slučaj ponovno izvršen |
| CARNOT01–03 | Opisani protokoli koriste korelacije, koherenciju ili memoriju; nisu svi ciklički strojevi | Ponovljen izvorni kod i provjere; ne prihvaća se prividno pobijanje bez bilance resursa |
| YM107 | Gruba pretraga 208 geometrija i 10.400 svojstvenih problema; najfiniji prikazani rezultat nije konvergirao | Povijesna evidencija i pouka za preciziranje; fotonski solver nije novi aktivni adapter ove verzije |
| ELEMENT04 | Neovisne numeričke metode slažu se do približno 3×10⁻⁹ u Z na 8 kontrola; stres RMSE jednostavne RMS aproksimacije ≈10,41 | Računska provjera modela nije otkriće novog kemijskog elementa; sačuvan kao povijesni izvor |
| BC18 | Kataloška i relacijska pretraga; nema izmjerenog učinka i sigurnosti kombinacije za ciljani ishod | Prenesena načelna razlika vrste dokaza; biomedicinske hipoteze nisu fizički zakoni ni potvrđene intervencije |

## Što nova fuzija dodaje

Povezuje šest postojećih fizikalnih paketa kroz jedan izvršni protokol te izvornom CORE-u predaje konkretne racionalne operatore. Novi upravljač zajednički vodi vrijeme, ulaze, izvorne sažetke, pretpostavke, rezultate i zasebnu provjeru. Prethodno odvojene datoteke sada imaju provjerljiv prijenos podataka između procesa.

Dva stvarna mosta su YM54 → Dirac → konačni operator → CORE te CHSH operator → PSD ograničenje → CORE. Ograničeni negativni test Schwarzschildove deformacije pokazuje nenulti Riccijev tenzor u vakuumskom zadatku. To ne znači pobijanje opće relativnosti: izmijenjena metrika može zahtijevati dodatni izvor energije i impulsa.

Slobodna numerička pretraga povećava mrežu kad ne zadovolji prag. Na mrežama 64, 128 i 256 razlika Schrödingerove evolucije prema Fourierovoj referenci iznosi približno 0,015538; 0,0039723; 0,00099854. Pogreška pada oko četiri puta po udvostručenju mreže; norma odstupa za manje od 8×10⁻¹⁵. Zadani prag 10⁻⁴ još nije dosegnut. Prošla je kontrola numeričkog postupka, ne tvrdnja da je postignuta tražena preciznost.

Usporedba objavljenog mionskog trajanja daje opisni ostatak približno −0,266 standardnih nesigurnosti, uz zaokružene ulaze i pretpostavljenu neovisnost pogrešaka. Objavljeni Bellov rezultat 2,42±0,20 i p=0,039 preuzeti su iz rada; sirovi događaji nisu ponovno analizirani. To su edukativne usporedbe poznatih mjerenja, ne novi neovisni eksperiment.

## Izvori izvana

- Bailey i sur. (1977), https://doi.org/10.1038/268301a0
- CERN pregled s γ=29,327(4) i τ₀=2,19711(8) μs: https://cds.cern.ch/record/133509/files/cer-000044091.pdf
- Hensen i sur. (2015), https://arxiv.org/html/1508.05949v1
- REGIONAL5: https://github.com/Frane12/DRNAS-SAT/actions/runs/45808404866
- Operatorske provjere: https://github.com/Frane12/DRNAS-SAT/actions/runs/45808384919
- YM24: https://github.com/Frane12/DRNAS-SAT/actions/runs/45808384975
- PCMAX: https://github.com/Frane12/AndroidGameTest/actions/runs/45598752868
- GENERAL10: https://github.com/Frane12/AndroidGameTest/actions/runs/45589461885
- GLOBAL LEARN: https://github.com/Frane12/AndroidGameTest/actions/runs/45797541153

## Odluka

Isporuka je reproducibilna istraživačka integracija, s 21 završenim zadatkom i 85 programskih kontrola. Sve povijesne metode nisu izvršno spojene, opća relativnost nije u cijelosti numerički implementirana, a kvantna teorija nije iscrpljena konačnim operatorima i slobodnim poljima. Znanstvenu revolucionarnost tek treba pokazati novim, neovisno potvrđenim predviđanjem. Ovdje je konkretan napredak da se odabrani automati stvarno izvršavaju, razmjenjuju provjerene rezultate i ostavljaju jasan trag ograničenja i neuspjeha.

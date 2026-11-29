# DRNAS K06 · konačni elektroslabi ostatak pri slobodnoj α

Pokreni `python3 run.py` uz Python 3, NumPy i SciPy. Rezultati su zapisani u rezultati.json. istrazivac.py, k04_model.json i stanje.json preuzeti su iz K05. run.py koristi njegov hadronski kernel i izdvajanje G_F iz trajanja života miona. Ciljna vrijednost nije dio jednadžbe za predikciju.

## Novi korak

ew.py izračunava realne, konačne on-shell jednopetljne članove Δρ i Δr_rem na skali μ=M_Z za probne jakosti. Integrali B0, B1, Bf i derivacija B0 pri nuli računaju se iz Feynmanova parametra, s razdvajanjem intervala na realnim nultočkama. Tri bosonska izraza za vlastite energije izravno se učitavaju iz fiksirane datoteke HEPfit nakon provjere sažetka SHA-256. Fermionske dvostruke sume i sastavljanje korekcija zasebno su implementirani. Δr_plus = Δα_lep + Δα_had − c²/s² Δρ + Δr_rem; posljednja dva člana zamjenjuju cijelu staru aproksimaciju teškim topom. Nema ponovnog dodavanja njezina vodećeg člana. Račun koristi dijagonalne fermionske generacije i fiksne mase. Brojčani ostatak sam za sebe ovisi o konvenciji razlaganja.

## Kontrola i fizička primjena

Na ulazima iz EWSMsetParameters.h u načinu za usporedbu sa ZFITTER-om dobiva se masa W na stablu 80,9386291213 GeV. Oba zasebna bezdimenzijska kontrolna rezultata iz EWSMEW1testclass.cpp ponovljena su unutar 3 × 10⁻¹⁵ apsolutno. Ta provjera koristi propisanu referentnu α i provjerava dvije implementirane kombinacije, a ne cijelu novu predikciju. U fizičkom računu zasebno se zadaju izmjerene mase W, Z i trajanje života miona, probna α se mijenja i jednadžba se numerički invertira. 137 iz referentnog testa ne prenosi se u fizičku granu.

Tri vrijednosti Q² spajanja iz K05 (4, 9, 12 GeV²) uparuju se sa svim trima trunciranjima dopunskog QCD doprinosa vodećem članu teškog topa (bez, prvi i drugi red u α_s/π). Korišteni su koeficijenti −2,8599 i −14,594 za masu pola te jednopetljno pokretanje α_s(M_Z)=0,1179 do m_t, s pet aktivnih okusa. Ovo je procjena doprinosa; nisu uključeni svi članovi mješovitih redova.

Središnja, već u K05 korištena točka 9 GeV² daje 135,95154; 136,36340; 136,43564. Raspon posljednje grane 136,40714–136,44721 odnosi se samo na skalu spajanja. Odvojeni pomak zbog nesigurnosti M_W približno je 0,099, a zbog koreliranih koeficijenata rešetkastog Padéova izraza 0,0040. Oni nisu ukupna teorijska pogreška. Usporedba nakon računa s CODATA 137,035999177 daje razliku 0,60036 ili 0,4381 %. Uvučene ovisnosti masenih i rešetkastih kalibracija još nisu u cijelosti provjerene.

## Otvoren sljedeći korak

Unaprijed zadržati sve tri skale spajanja i poboljšati visokoskalsku, još slobodno-kvarkovsku aproksimaciju Adlerove funkcije. Provjeriti pragove i nastavak iz prostornolikog u vremensko područje na zasebnom objavljenom QCD rezultatu. Zasebno procijeniti mješovite ostatke i nedostajuće čiste elektroslabe dvije petlje. Ne uvoditi tablični Δr ili parametar odabran prema razlici do mjerenja. Vrijednost α i dalje je ovdje određena uvjetno iz drugih izmjerenih parametara.

## Izvori i licenca

HEPfit Collaboration, commit b4872aae98b598683a054ee777c6d6c33abcca18. Izvorne neizmijenjene datoteke i GPL licenca su u upstream. Novi K06 izračun povezan s njihovim izrazima dostupan je pod GPL-3.0-or-later. https://github.com/silvest/HEPfit/tree/b4872aae98b598683a054ee777c6d6c33abcca18/StandardModel

QCD doprinos teškom topu: https://arxiv.org/abs/hep-ph/9502291

Rešetkasti Padéov oblik i kovarijanca: https://arxiv.org/html/2511.01623v1 (5.67–5.68)

Ulazi: https://pdg.lbl.gov/2024/reviews/rpp2024-rev-phys-constants.pdf ; referentna α: https://physics.nist.gov/cuu/pdf/RevModPhys.97.025002.pdf

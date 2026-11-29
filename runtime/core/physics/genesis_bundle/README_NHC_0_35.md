# DRNAS GENESIS 0.35.0 — Non-Abelian Yang–Mills Discovery

Razvojna nadogradnja stvarnog GENESIS-a 0.34.0. Novi `nonabelian` adapter prolazi kroz zajednički NHC dispatcher, NEMESIS i Memory Firewall. NHC pokrivenost: 15 od 33 ulaza. Ostali ulazi nisu automatski certificirani. Prethodni moduli i istraživačke arhive su zadržani.

## Pokretanje

U direktoriju `DRNAS_GENESIS_0_13` uz Python 3 i SymPy:

```sh
python run_all.py nonabelian example_nonabelian_su2.json --seconds 24 --memory research.sqlite
python run_all.py nonabelian example_nonabelian_su3_family.json --seconds 24 --memory research.sqlite
python run_all.py nonabelian example_nonabelian_su3_broken.json --seconds 24
python run_all.py nonabelian example_nonabelian_su3_family.json --memory research.sqlite --memory-only
python benchmark_nonabelian_035.py direct SU2
python benchmark_nonabelian_035.py direct SU3
python benchmark_nonabelian_035.py integration SU2
python benchmark_nonabelian_035.py integration SU3
python benchmark_nhc_deep.py
```

`--audit FILE` prima očišćeni `certificate` iz `verified_claims[0]`. Samostalan generator `nonabelian_engine.py` nije provjeravatelj. `--seconds` ograničava preostalo vrijeme podprocesa i faza; nema dokaza tvrde real-time granice za cijeli proces. `--budget` ograničava uzorkovanje po fazi (najviše 12 točaka za fit i 16 za lokalne napade); ne broji svaku skalarnu operaciju. `--nemesis-seconds 0` isključuje dodatni napad prije NHC-a. Mali ZIP raspakirati preko čiste 0.34.0 kopije.

## Matematički ulaz i konvencije

SU(2) i SU(3), antihermitski generatori u matricama 2x2 odnosno 3x3; realni racionalni koeficijenti u bazi `i(Ekk-E(k+1)(k+1)), Eij-Eji, i(Eij+Eji)` (nije ortonormirana). `g` je realni konstantni parametar, ne dinamičko polje. Za provjeru na konkretnom g dopušteni su racionalni g s |g| <= 100. `family` nema zadanu vrijednost g.

Za bilo koji par koordinata uzimamo `A=A_mu`, `B=A_nu`, `P=partial_mu A_nu`, `Q=partial_nu A_mu`, `C=[A,B]`. Lokalna infinitesimalna simetrija je delta A_mu = partial_mu epsilon + g[A_mu,epsilon]. Polja i neovisni lokalni jetovi su proizvoljni; mješovita derivacija epsilon ima zajednički simetrični jet. Kandidatski tenzor `F = aP+bQ+cC`. Kandidatska gustoća je linearna kombinacija 6 članova u redoslijedu PP,PQ,QQ,PC,QC,CC, gdje je unutarnji produkt `<X,Y>=-tr(XY)`. Svrha: delta F=g[F,epsilon], delta L=0 za svaki lokalni jet. To je stroga invarijantnost, ne samo invarijantnost do divergencije.

- `mode=synthesize`: obvezni `group` (`SU2` ili `SU3`), `dimension` (2 ili 4), `coupling` (racionalni string ili int). Normalizacije a=1 i koeficijent PP=1/2. NHC verificira i egzaktni rang 2 za tri tenzorska koeficijenta te rang 5 za šest akcijskih koeficijenata: s normalizacijama rješenje je jedinstveno u zadanom ansatzu.
- `mode=check`: isti ulazi uz `tensor` (3 racionalna broja) i `action` (6 racionalnih brojeva), oba nenulta; potvrda ili egzaktni protuprimjer. Provjerava kovarijantnost i invarijantnost, ne nužno da nezavisno zadana akcija ima baš normu nezavisno zadanog F.
- `mode=family`: obvezni samo `group`, `dimension`, `mode`. Izlaz su `tensor_family` i `action_family`, s po tri koeficijenta [konstanta, g, g^2] za svaki član. Ovaj način dokazuje identitet za svaku realnu konstantu g, ne opći teorem jedinstvenosti.

Na 4D Minkowskijevoj pozadini (-,+,+,+) iz iste parne gustoće, s unaprijed propisanim predznakom za vremenske/prostorne parove, slijedi L = -1/4 <F_mu_nu,F^mu_nu> uz zbrajanje preko uređenih parova. Ne radi se o simulaciji svih 4D jednadžbi gibanja. Egzaktna provjera je generička za svaki par; zbroj lokalno invariantnih članova je invariantan.

## Generiranje, NHC i protivnik

1. Generator gradi matricu nužnih linearnih uvjeta iz determinističkih uzoraka racionalnih jetova. Rješava egzaktno. Ako pretraga samo derivacijskih članova ne uspije, prelazi na punu bazu. Ne umeće gotove koeficijente sprege. Za `family` generira tri rješenja za g=-1,0,1 i interpolira polinome stupnja najviše dva.
2. NEMESIS traži nenulti rezidual na dodatnim racionalnim jetovima, u `family` i pri g=2/3 i -5/4. Nalaženje svjedoka nije dokaz dok ga NHC ponovno ne provjeri; nenalaženje svjedoka nije dokaz.
3. Zasebni auditor `audit_nonabelian.py` proširuje svaki rezidual u egzaktni rijetki polinom nad QQ(i), s 24 ili 64 realna jet-koeficijenta (i dodatnim simbolom g za family). Provjerava sve koeficijente, ne uzorke. Auditor nema import generatora. Generator i auditor ipak dijele definiciju baze i koriste SymPy; ovo nije neovisna treća strana. Rang fiksne sinteze auditor provjerava eliminacijom racionalnih koeficijenata cijelog polinoma. NHC strogo validira strukturu i hash zadatka.
4. Memory Firewall ponavlja certifikaciju pri spremanju i učitavanju; ne vjeruje zapisu statusa. Zasebna SQLite politika prioritizira metode po uspjehu (uspjesi+1)/(pokušaji+2) u kontekstu grupa i nulta/nenulta sprega odnosno family. Uspjeh prethodnog zadatka nije dokaz novoga. Nema automatske generalizacije izvan ansatza.

Dobivena simbolička obitelj: F=P-Q+g C; L_pair=1/2 <F,F>; koeficijenti L_pair su (1/2,-1,1/2,g,-g,g^2/2). Poznata Yang–Millsova struktura, rekonstruirana iz zadane simetrije i baze, a ne nova fizikalna teorija.

## Statusi i ograničenja

`PASS + YM_PAIR_CERTIFIED` je egzaktni lokalni identitet; `PASS + YM_FAMILY_CERTIFIED` je egzaktni polinomski identitet za slobodni realni g; `PASS + YM_PAIR_REFUTED` je potvrda egzaktne refutacije zadane parne tvrdnje. `UNKNOWN` znači da nema provjerenog certifikata. `physical_validation=false` uvijek: nema fizikalnog mjerenja.

Ne tvrdi se otkrivanje same SU(2)/SU(3) grupe, samostalno izvođenje vrijednosti g, potpuni katalog invarijanti, neabelov Noether II auditor, stvarna kvantizacija, renormalizacija, dokaz masenog procjepa, stabilnost, miješane SU(2)xSU(3) sprege, materijska polja ili opći inverzni problem. Baza, simetrija, stupanj, metrički predznak i normalizacije zadani su tijekom razvoja. Pretraga se ne proširuje na proizvoljne djelatne teorije. Potpuna integracija YM-a i CORE-a nije dovršena. NHC nije dokazano imun na sve greške; nema sandboxa od izmjene izvršnog koda. Testovi su sintetički, uključuju ponovljene srodne modele i mutacije, ne neovisne fizikalne eksperimente.

## Testovi

Egzaktni ciklusi (oba su završila): 346/346 za SU2, 346/346 za SU3. Ukupno 692/692. 16 fiksnih sinteza i 4 simboličke provjere (dvije grupe, dvije dimenzijske oznake; isto parno matematičko jezgro); 144 NEMESIS svjedoka; 144 mutacije tenzorskih i akcijskih koeficijenata; 144 izmjene vrijednosti svjedoka; 108 mutacija simboličkih obitelji; ostalo: shema, hash, provjera valjanih modela, specijalizacija i nevaljani ulazi. Prvi zajednički ciklus i prvo izdvojeno procesno pokretanje nisu dovršili integracijski dio unutar izvršnog limita; odvojeni logovi čuvaju konačne cikluse.

Završni procesni ciklusi: 12/12 SU2 i 12/12 SU3, uključujući dispatcher, ručni audit, replay fiksnog i simboličkog dokaza, NEMESIS i pokušaj trovanja memorije. Četiri nova uparena zadatka, hladno 8 pokušaja / 22.60 s; naučeno 4 pokušaja / 24.96 s; svi dokazi valjani. Manje pokušaja nije dovelo do manjeg zidnog vremena. Procesi su se preklapali, to nije kontrolirani benchmark brzine. Raniji NHC Deep: 436/436. Ukupno 1152/1152 završnih provjera (716 novih, 436 ponovljenih). Ostali stariji regresijski ciklusi nisu ponovljeni. `nonabelian_035_results.json` je sažetak, pojedinačni JSON zapisi sadrže svaku provjeru i primjere certifikata.

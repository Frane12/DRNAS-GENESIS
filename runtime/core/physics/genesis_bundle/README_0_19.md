# DRNAS GENESIS 0.19.0 — Causal Memory 3+1

Kumulativna nadogradnja 0.18.0; postojeći moduli sačuvani. Nova ruta `causal4` u `DRNAS_GENESIS_0_13/run_all.py`.

## Reprodukcija

```
cd DRNAS_GENESIS_0_13
python benchmark_causal4.py
python run_all.py causal4 example_causal4.json
python run_all.py causal4 example_causal4.json --audit certificate_causal4.json
python benchmark_causal.py
```
Solver i auditor koriste standardnu Python biblioteku (Fraction); benchmark koristi SymPy. Vanjsko vremensko ograničenje nameće dispatcher. Parovi izvora i događaja ograničeni su budžetom.

## Model

Potpis (-+++), c=1. ds²=a(eta)²(-deta²+dx²+dy²+dz²). Ravni prostor a=1; ravni presjek de Sitterova prostora a=-1/(H eta), eta<0. Jednadžba (Box-xi R)U=-S, uz retarded početne uvjete. Minimalna sprega xi=0, konformalna xi=1/6. Ulazni izvori su komovirajući prostorni delta-izvori, s vremenskom težinom p(eta) u a^4 S=p delta³. Izlaz prikazuje 4*pi*U. Za s=eta-r, direktni dio je p(s)/(a(eta)a(s)r), a rep H² integral od -infinity do s p(t)dt samo kod ds_minimal. Izvor mora biti prostorno odvojen od detektora, s egzaktnom racionalnom komovirajućom udaljenošću. Pravokutni ili glatki (normalizirani kvartički) vremenski puls. Vrijednost pravokutnog pulsa na samom rubu definirana je nulom; distribucijski opis ne ovisi o izboru rubne vrijednosti. Doprinosi se čuvaju po kanalu i izvoru. Za izravnu null putanju računa se g=a_emit/a_recv i paralelno transportirana četverobrzina komovirajućeg emitera u ortonormiranoj tetradi detektora: ((g+1/g)/2, (g-1/g)/2 n). Transport je geometrijski izračun hipotetske izravne zrake čak i kada izvor nije aktivan, nije transport cijelog repa.

Poznati Greenovi operatori: Y.-Z. Chu, A Line Source In Minkowski For The de Sitter Spacetime Scalar Green's Function, arXiv:1305.6933, doi:10.1063/1.4895506; D. Glavan et al., Physics Letters B 798 (2019) 134944, eq. (24) / retarded kernel (https://doi.org/10.1016/j.physletb.2019.134944). Ovdje koristimo suprotan predznak izvora prema izričitoj jednadžbi iznad. Nema tvrdnje o novosti tih jezgri.

## Izvršene provjere

24 generirane obitelji x 3 pozadine = 72 zadatka (216 događaja, 432 parova izvora i događaja), svaki verificiran racionalnim auditorom; još 72 transformirane varijante (rotacija i translacija prostora), 72 izmijenjena certifikata odbijena; 4 negativne provjere ulaza; 3 nulta simbolička ostatka jednadžbi izvan izvora i 2 transportna ostatka. Racionalni auditor dijeli validaciju, udaljenost i format, ali ne primitiv integrala (egzaktna Booleova kvadratura) niti zapis transportne formule (ekvivalentan algebarski izraz); nije neovisno izvođenje cijele Greenove funkcije. Stari 0.18 benchmark ponovno pokrenut. Rezultati u causal4_results.json i regression_causal_0_18_in_0_19.log. Testovi su razvojni i sintetički.

Primjer: H=1/2, puls amplitude 2 na [-8,-6], razmak r=1, događaji eta=-8,-6,-3. Za ds_minimal: direktni dio 0,315/8,0; rep 0,1/2,1. U ds_conformal rep je uvijek 0. Jednak densitizirani izvor nije nužno jednaka fizička emisija na različitim pozadinama. Ovaj primjer je poznata razlika Greenovih operatora, a ne nova fizika.

## Ograničenja

Propisane 3+1 pozadine, bez gravitacijske povratne reakcije, bez crne rupe, bez kvantnog stanja i bez stvarnih tenzorskih Greenovih funkcija. Curvature tail nije dokaz trajne memorije u svim geometrijama, niti dokaz promjene konstanti. Transport samo četverobrzine duž izravne null zrake. Ne provodi se autonomna sinteza novih zakona; izbor pozadina, izvora i pravila zadao je asistent. Nije integrirano s native CORE-om ni GitHubom. Katalog nepoznatoga proširen ručno.

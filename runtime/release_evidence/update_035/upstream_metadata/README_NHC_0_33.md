# DRNAS GENESIS 0.33.0 — Noether Discovery

Razvojna nadogradnja verzije 0.32.0. Novi NHC ulaz `noether` traži formalne lokalne Noetherove identitete za skalarno polje u 1+1 dimenzija. Sve prethodne komponente i istraživačke arhive zadržane su. Ova verzija ne dokazuje opće zakone prirode, globalnu egzistenciju PDE rješenja niti Yang–Millsov problem.

## Pokretanje

Iz `DRNAS_GENESIS_0_13` uz postojeće Python ovisnosti (SymPy):

```sh
python run_all.py noether example_noether_driven.json --seconds 10
python run_all.py noether example_noether_boost.json --seconds 10
python run_all.py noether example_noether_false.json --seconds 10
python run_all.py noether example_noether_broken_time.json --seconds 10
python run_all.py noether example_noether_transfer_source.json --memory noether.db --seconds 10
python run_all.py noether example_noether_transfer_target.json --memory noether.db --seconds 10
python run_all.py noether example_noether_transfer_target.json --memory noether.db --memory-only
python benchmark_noether_033.py
```

`--adaptive` je dopušten, ali nije potreban za `noether`; `--budget` ograničava broj stupaca u punom prostoru pretrage. `--seconds` ograničava radne faze i podprocese, nije certificirana ukupna zidna granica. `--nemesis-seconds 0` isključuje dodatni napad na kandidat. `--audit FILE` provjerava pojedinačni NHC certifikat. Izravni `noether_engine.py` je samo generator, ne javni certifikator. Nadogradnja malim ZIP-om: raspakirati preko čiste verzije 0.32.0 u zasebnoj radnoj kopiji.

## 1. Ulaz i matematička domena

Polinomi su popisi članova `[koeficijent, [e_t,e_x,e_u,e_p,e_q]]`; p=u_t, q=u_x. Koeficijent je cijeli broj ili racionalni niz (npr. `"-2/3"`), bez floatova. `lagrangian`: racionalna polinomska gustoća L(t,x,u,p,q) ukupnog stupnja najviše 4; `current_degree`: granica stupnja Jt i Jx, 1–4. Nema višepoljnih, višedimenzionalnih, višerednih ili nepolinomskih Lagrangiana. Najviše 128 članova po ulaznom polinomu. Isključuje se identički nulti Eulerov izraz (rubna gustoća bez jednadžbe gibanja).

Opcionalno `characteristic`: zadana nekonstantna ili nenulta konstantna evolucijska karakteristika Q(t,x,u,p,q) stupnja najviše 2. Bez tog polja automat sam traži nenulti Q. Alternativno `candidate`: točno `{Q,Jt,Jx}` za provjeru izričito predložene tvrdnje. Ne mogu se istodobno zadati `characteristic` i `candidate`.

## 2. Formalna dedukcija

Na prostoru drugog jeta (t,x,u,p,q,a=u_tt,b=u_tx,c=u_xx) ukupne derivacije funkcije prvih jetova glase:

D_t = partial_t + p partial_u + a partial_p + b partial_q,
D_x = partial_x + q partial_u + b partial_p + c partial_q.

E(L) = L_u - D_t L_p - D_x L_q. Traži se formalni identitet

D_t Jt + D_x Jx + Q E(L) = 0.

Ako vrijedi, za glatko rješenje E(L)=0 slijedi lokalni zakon očuvanja. Prva varijacija L po evolucijskom generatoru Q zadovoljava pr_Q L = Q E(L) + D_t(L_p Q) + D_x(L_q Q), pa pr_Q L = D_t(L_p Q - Jt) + D_x(L_q Q - Jx). To je varijacijska simetrija do divergencije. Globalni integral naboja zahtijeva dodatne uvjete regularnosti i rubnog toka. Ne tvrdi se da je pronađena jedinstvena ili potpuna baza svih simetrija; ekvivalentne struje mogu se razlikovati za identički bezdivergentne članove.

### Samostalna pretraga

1. `shift`: strogi pomak polja, Q=1 ili zadani racionalni višekratnik, J=(L_p Q,L_q Q).
2. `translations`: vremenska/prostorna translacija, Q=p ili q, struja s odgovarajućim oduzimanjem L. Provjerava i eksplicitnu ovisnost koordinata kroz puni rezidual, ne pretpostavlja simetriju.
3. `kernel`: sastavlja racionalnu linearnu matricu s nepoznatim koeficijentima Q,Jt,Jx. Stupci su Q_i E(L), D_t m_j, D_x m_j. Traži jezgru, ignorira smjerove Q=0, normalizira nenulti Q. Za zadani Q koristi samo taj stupac i rekonstruira struju. SymPy DomainMatrix obavlja pretragu; NHC auditor ne koristi njezin rezultat kao autoritet.

## 3. NHC i NEMESIS

`audit_noether.py` zasebno računa rijetke polinome nad Fraction, sve koeficijente E i reziduala. Provjerava identitet izvan rješenja jednadžbe (off shell), ne samo na numeričkim putanjama. Provjeravatelj dijeli strogi parser s generatorom, ali ne njegovu simboličku derivaciju niti linearnu algebru. `noether_nemesis.py` zasebno evaluira derivacije u racionalnim točkama prostora jetova. Nenulti rezidual je egzaktan protuprimjer predloženog identiteta; nepostojanje pronađenog svjedoka nije dokaz. Ako kandidat nije izričito zadan, protuprimjer samo odbacuje kandidat i pretraga se nastavlja. Svi certifikati vezani su uz hash cijelog zadatka i strogu shemu bez slobodnih tvrdnji.

- PASS + NOETHER_IDENTITY_CERTIFIED: navedeni identitet egzaktno vrijedi u zadanoj domeni.
- PASS + NOETHER_IDENTITY_REFUTED: egzaktno opovrgnut izričito zadani identitet; PASS označava dokaz refutacije, ne valjanost hipoteze. Ne znači da drugi oblik struje nije moguć.
- UNKNOWN: nema dokaza unutar provjerenog postupka. Ne znači da zakon ne postoji.
- physical_validation=false: nema empirijske potvrde.

## 4. Adaptivno učenje i prijenos

SQLite `noether_methods` pohranjuje pokušaje/uspjehe metoda za kontekst (stupanj L, stupanj struje, postoji li zadani Q); prioritet (uspjesi+1)/(pokušaji+2). To nije dokazna memorija. `noether_sources` samo je indeks do najviše četiri novija izvora. Izvorni certifikat učitava i ponovno provjerava Memory Firewall. Najprije se stara struja s Q ponovo provjeri na novom modelu; ako ne vrijedi, može se prenijeti samo Q i izvesti nova struja. Svaka ciljna tvrdnja zasebno prolazi NHC. Krivotvoreni indeks ili zapis ne može sam dodijeliti PASS. Ovaj protokol nije sigurnosni sandbox protiv izmjene izvornog koda/izvršne okoline. Pohranjuje se kandidat, a ne autoritativni status.

## 5. Demonstracije

- Slobodno polje: L=(p²-q²)/2. Q=1, Jt=p, Jx=-q.
- Masivno polje: L=(p²-q²-u²)/2. Samostalni prelazak sa strogog pomaka na translaciju; Q=p, Jt=(p²+q²+u²)/2, Jx=-pq.
- Nelinearno polje s potencijalom u⁴/4: izvodi struju vremenske translacije s potencijalom u energiji.
- Pobuda ovisna o prostoru i vremenu: L=(p²-q²)/2+txu. Oba jednostavna pristupa ne uspijevaju; puna pretraga samostalno nalazi Q=1, Jt=p-t²x/2, Jx=-q. E=tx-u_tt+u_xx, stoga D_t Jt+D_x Jx=-E. Strogi pomak L nije nula, ali delta L=tx=D_t(t²x/2), dakle simetrija do rubnog člana.
- Zadana Lorentzova karakteristika Q=x p+t q za masivno polje: puna pretraga izvodi struju, koja se egzaktno provjerava. Ovdje je simetrija zadana, nije samostalno otkrivena.
- Zadani Q=t za slobodno polje: struja Jt=tp-u, Jx=-tq; rubni član je nužan.
- Lažni Q=1, J=(p,-q) za masivno polje: NEMESIS daje svjedok u=1, ostali jetovi 0, rezidual -1.
- Vremenski ovisan potencijal L=(p²-q²)/2+tu², zadan Q=p: UNKNOWN, ne tvrdnja o općoj nemogućnosti.

## 6. Granice

Konačan racionalni prostor kandidata, jedan tip PDE-a, bez nelinearne numeričke evolucije PDE-a, bez složenih/gauge-tenzorskih teorija, bez automatske dimenzijske interpretacije. Noetherov identitet nije novi teorem prirode. NHC pokrivenost 13/31 ulaza; preostalih 18 i dalje nemaju adapter. Nije izvršena potpuna fuzija YM/CORE. Testovi su sintetički razvojni, ne slijepi vanjski benchmark. Broj kontrola uključuje ponovljene i povezane napade.

## 7. Izvršena validacija

- `benchmark_noether_033.py`: 752/752 dovršene kontrole; 60 egzaktno izvedenih struja (24 s automatski traženim Q, 36 sa zadanim Q), 60 napada na valjane struje bez svjedoka, 60 potvrđenih NEMESIS refutacija, 480 krivotvorina certifikata i 60 krivotvorina svjedoka, 32 dodatne dispatcher/domain/memory/transfer/policy kontrole.
- Upareni test šest novih pobuđenih modela: 18 pokušaja hladno i 6 nakon učenja; oba režima dokazala svih šest. Prijenos prethodnog dokaza isključen je brisanjem indeksa izvora između uparenih testova. To nije općenito ubrzanje.
- Memorija: novi maseni parametar zahtijevao je prijenos Q i izvod nove struje; dodatna konstanta u L dopustila je egzaktni prijenos postojeće struje. Vremenski ovisni potencijal nije dobio nedokazani PASS. Šest napada na memoriju/indeks odbijeno.
- `benchmark_nhc_deep.py`: 436/436 ponovljenih ranijih kontrola. Ukupno 1188/1188, uključujući povezane kontrole i regresije. Prvi duži ciklus prekoračio je izvršni limit; cjelovit novi ciklus je potom ponovljen. Ostali stariji regresijski ciklusi nisu svi ponovljeni.
- Rezultati u `DRNAS_GENESIS_0_13/noether_033_results.json` i logovima. `nhc_deep_0_33_test.log` čuva regresijski izlaz. Demonstracije `noether_*_demo.json` su izdvojena prethodna izvršavanja; ne dodaju se ukupnom broju kontrola.
